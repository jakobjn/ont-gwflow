"""What an operator sees when `validate` checks a campaign, what gwflow then plans, and the scores of a small campaign.

The tools are the real ones, except for DeepVariant, whose image is too large.
"""

import hashlib
import json
import os
import re
import subprocess
import tomllib
from pathlib import Path

import pytest
import synthetic_reads as synthetic
from gwflow_ont_read_intake import inspect, samtools_command
from gwflow_ont_samples import PUBLIC_RUNS
from in_image import in_image
from synthetic_sample import MALE, Genome, Person

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
TINY = Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json"
MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
MODIFIED = f"{MODEL}_5mC_5hmC@v2.0.1"
RUN = synthetic.run_id(1)
GRAPHS = ("loo_minigraph_gfa", "loo_vg_graph", "loo_vg_distances", "loo_vg_minimizers", "loo_vg_zipcodes",
          "loo_vg_graph_chr20")
ARM_GRAPHS = "loo_vg_haplotypes", "loo_minigraph_xg", "loo_minigraph_segments", "loo_minigraph_contigs"  # Only the arms A1 and A2 read these.
GENOME_BASES = 100_000  # The tiny reference has 100 kb of chr20 without N, and chrM, which does not count.


def alignment(genome, run=RUN, **options):
    """An alignment in the form of a published one: 60 reads of 5 kb, which are 3x of the tiny reference."""
    options = {"model": MODEL, "modified": MODIFIED} | options
    group = synthetic.read_group(run, sample=genome.lower(), SM=genome.lower(), **options)
    reads = synthetic.make_reads(run, 60, group, lengths=[5000] * 60)
    return synthetic.ubam(reads, group, references=[("chr20", GENOME_BASES)], aligned=True)


def entry(genome="HG002", content=None, **changed):
    """A genome of a campaign with one run, whose file is `HG002.bam`."""
    content = content or alignment(genome)
    run = {"key": "R1", "run_id": RUN, "path": f"{genome}.bam", "checksum": f"md5:{hashlib.md5(content).hexdigest()}"}
    return {"key": genome, "runs": [run | changed]}


def campaign(*genomes, **changed):
    return {"schema_version": 2, "purpose": "fit", "depth": 1.5, "seed": 7, "genomes": list(genomes)} | changed


def listed(path, **origin):
    """The entry of a file next to the manifest of a bundle."""
    content = path.read_bytes()
    return {"path": path.name, "size": len(content), "sha256": hashlib.sha256(content).hexdigest()} | origin


@pytest.fixture
def bundle(tmp_path):
    """The tiny reference bundle, with truth sets and strata that nothing reads."""
    document = json.loads(TINY.read_text())
    for file in document["files"].values():
        file["path"] = os.path.relpath(TINY.parent / file["path"], tmp_path)
    # As in the human release, only HG002 has a truth of the structural variants. The graphs with HG002 in them are not here, so nothing can take them.
    names = [f"benchmark_{truth}_{kind}" for truth in ("HG002_small", "HG003_small", "HG002_sv") for kind in ("vcf", "tbi", "bed")]
    for name in [*names, "benchmark_stratum_MHC", "benchmark_stratum_segdups", "tandem_repeats_bed", "genes_gff3", *GRAPHS, *ARM_GRAPHS, "qdnaseq_bins"]:
        (tmp_path / name).write_text(name)
        document["files"][name] = listed(tmp_path / name, source=document["files"]["fasta"]["source"] | {"version": "a truth set"})
    path = tmp_path / "bundle.json"
    path.write_text(json.dumps(document))
    return path


@pytest.fixture
def start(run_directory, bundle):
    """Start a run directory with a campaign and its BAM files. `options` are those of `run_directory`."""
    def start(document, files=None, images=None, bundle=bundle, **options):
        site = re.sub(r"(?m)^bundle = .*$", f'bundle = "{bundle}"', (EXAMPLE / "site.toml").read_text())
        site = re.sub(r"(?m)^cores = .*$", "cores = 1", re.sub(r"(?m)^memory = .*$", 'memory = "1g"', site))
        run = run_directory(EXAMPLE, **options,
                            files={"study.json": document, "site.toml": site} | (files or {"HG002.bam": alignment("HG002")}))
        images = dict.fromkeys(re.findall(r"^\[resources\.([\w.]+)\]", site, re.MULTILINE), run.placeholder_image()) | (images or {})
        run.write("site.toml", site + "\n[images]\n" + "".join(f'{stage} = "{image}"\n' for stage, image in images.items()))
        return run
    return start


def validate(run, *options):
    bundle = tomllib.loads((run.path / "site.toml").read_text())["reference"]["bundle"]
    return run.command("gwflow-ont-benchmark", "validate", "study.json", "--bundle", bundle, *options, check=False)


def accepted(run, *options):
    result = validate(run, *options)
    assert result.returncode == 0, result.stderr
    return run


def refused(run):
    """The problems that validate reports, one for each line."""
    result = validate(run)
    assert result.returncode == 1 and "No manifest was written" in result.stderr, result.stderr
    assert not (run.path / "campaign.json").exists()
    return result.stderr


SMALL = "deepvariant", "longcalld"
SVS = "sniffles2", "cutesv", "svpg", "longcalld_sv", "cutesv_unlimited", "svpg_unlimited", "consensus"
MERGED = "merge", "tiers_pass", "tiers_check", "resolve_pass", "resolve_check"
DEPTH = "read_depth", "qdnaseq"  # The tiny reference has no chrX and chrY, so CNVpytor does not run.


def needed(run, task):
    """The Tasks that one Task needs, itself included."""
    preview = run.gwflow("run", "--dry-run", task).stdout
    return set(re.findall(r"^Task (\S+__\S+) ", preview, re.MULTILINE))


def test_the_production_tasks_are_planned_without_the_gates(start):
    second = alignment("HG002", run=synthetic.run_id(2))
    genome = entry()
    genome["runs"].append(entry(content=second, key="R2", run_id=synthetic.run_id(2), path="second.bam")["runs"][0])
    run = accepted(start(campaign(genome), {"HG002.bam": alignment("HG002"), "second.bam": second}))
    called = [f"{task}__HG002.A3" for task in ("align", "karyotype", "deepvariant", "longcalld", "sv", "cnv", "backbone", "phase", "counts", "cutesv_unlimited", "svpg_unlimited")]
    children = [f"{task}__HG002.A3/{child}" for task, names in {
        "sv": ("sniffles2", "cutesv", "svpg", "consensus"), "cnv": ("qdnaseq", "merge"), "backbone": ("merge", "tiers", "windows", "graph", "resolve", "verdict")}.items() for child in names]
    # Only the last callset has a phase, and its variants are those of `resolve`.
    scored = {"prepare": (*SMALL, *MERGED, "phased"), "happy": (*SMALL, *MERGED), "vcfdist": (*SMALL, *MERGED, "phased"), "phase_errors": ("phased",), "truvari": (*SVS, *MERGED), "overlap": (*SVS, *MERGED, *DEPTH),
              "error_overlap": ("small", "svs", "large")}
    assert run.plan() == dict.fromkeys([
        "reset__HG002", "intake__HG002.R1", "intake__HG002.R2", *called, *children, "prepare__HG002",
        *(f"{scorer}__HG002.A3.{callset}" for scorer, callsets in scored.items() for callset in callsets)], "run")
    # One score needs both runs and the truth, but nothing of the other caller or scorer. The tiny reference has no chrX or chrY, so
    # DeepVariant does not need the karyotype here.
    aligned = {"reset__HG002", "intake__HG002.R1", "intake__HG002.R2", "align__HG002.A3"}
    assert needed(run, "happy__HG002.A3.deepvariant") == aligned | {
        "deepvariant__HG002.A3", "prepare__HG002", "prepare__HG002.A3.deepvariant", "happy__HG002.A3.deepvariant"}
    assert needed(run, "truvari__HG002.A3.svpg_unlimited") == aligned | {"svpg_unlimited__HG002.A3", "truvari__HG002.A3.svpg_unlimited"}


def test_each_comparison_reads_the_errors_of_the_callers_that_it_judges(start):
    run = accepted(start(campaign(entry())))
    for name, scorer, callsets in (("small", "happy", SMALL), ("svs", "truvari", ("sniffles2", "cutesv", "svpg", "longcalld_sv")),
                                   ("large", "overlap", ("read_depth", "sniffles2", "cutesv_unlimited", "svpg_unlimited", "longcalld_sv"))):
        found = {task for task in needed(run, f"error_overlap__HG002.A3.{name}") if task.split("__")[0] in ("happy", "vcfdist", "truvari", "overlap")}
        assert found == {f"{scorer}__HG002.A3.{callset}" for callset in callsets}


def test_spectre_can_be_measured_before_production_switches_it_on(start):
    """The science profile is a part of its package, so the workflow file of this campaign changes it."""
    run = accepted(start(campaign(entry())))
    run.write("workflow.py", "from gwflow_ont_benchmark import register\n\nreleased = register.science_parameters\n"
              "register.science_parameters = lambda stage: released(stage) | ({'with_spectre': True} if stage == 'cnv' else {})\n" + (EXAMPLE / "workflow.py").read_text())
    assert run.dependencies()["cnv__HG002.A3/spectre"] == {"cnv__HG002.A3/coverage", "deepvariant__HG002.A3"}
    assert "overlap__HG002.A3.spectre" in run.plan()


# Writes what the scorers and the two callers without a limit get. A plan does not show which file of a Task another one reads, or its filters.
SPY = """import json
from pathlib import Path

from gwflow_ont_benchmark import register, scoring

seen = {}


def spy(module, name, describe):
    template = getattr(module, name)

    def call(**inputs):
        seen.setdefault(name, []).append(describe(inputs))
        return template(**inputs)
    setattr(module, name, call)


def calls(callset, vcf, filters):
    return [callset.split(".")[-1], vcf.task_name.removesuffix("__HG002.A3"), vcf.name, sorted(filters)]


spy(scoring, "truvari_scores", lambda inputs: calls(inputs["calls"].callset, inputs["calls"].vcf, inputs["calls"].filters))
spy(scoring, "prepared_callset", lambda inputs: None if inputs["role"] == "truth" else calls(inputs["callset"].key, inputs["callset"].vcf, inputs["filters"]))
for caller in ("cutesv", "svpg"):
    spy(register, f"{caller}_call", lambda inputs: inputs["parameters"].max_sv_length)
"""


def test_each_stage_is_scored_from_its_own_calls(start):
    run = accepted(start(campaign(entry())))
    run.write("workflow.py", f'{SPY}\n{(EXAMPLE / "workflow.py").read_text()}\nPath("seen.json").write_text(json.dumps(seen))\n')
    run.gwflow("status")
    seen, passed = json.loads((run.path / "seen.json").read_text()), [".", "PASS"]
    merged = [["merge", "backbone", "merge_vcf", passed], *([f"{step}_{tier}", "backbone", f"{step}_vcf", [value]]
                                                            for step in ("tiers", "resolve") for tier, value in (("pass", "PASS"), ("check", "check")))]
    assert [row for row in seen["prepared_callset"] if row] == [
        ["deepvariant", "deepvariant", "vcf", passed], ["longcalld", "longcalld", "small_vcf", passed], *merged, ["phased", "phase", "vcf", ["PASS"]]]
    assert seen["truvari_scores"] == [
        ["longcalld_sv", "longcalld", "sv_vcf", passed], *([caller, "sv", f"{caller}_vcf", passed] for caller in ("sniffles2", "cutesv", "svpg", "consensus")),
        *merged, ["cutesv_unlimited", "cutesv_unlimited", "vcf", passed], ["svpg_unlimited", "svpg_unlimited", "vcf", passed]]
    chr1 = 248_956_422  # The longest chromosome
    assert all(limit > chr1 for caller in ("cutesv", "svpg") for limit in seen[f"{caller}_call"])


# Writes the command and the files of every job, by the Task that the workflow adds. The children of a composite are added just before it.
JOBS = """import json
from pathlib import Path

from gwflow import CompositeTask, Workflow

tasks, jobs = {}, []


def described(file):  # The path of a file from outside, or the job or Task that makes it
    if hasattr(file, "target"):
        return f"{file.target.name}/{file.filename}"
    return f"{file.task_name}:{file.name}" if hasattr(file, "task_name") else str(file)


def recorded(add):
    def task(self, definition, *, alias, key=None, **options):
        for name, target in getattr(definition, "targets", {}).items():
            jobs.append([alias, name, target.spec, {path: described(file) for path, file in target.stage_as.items()}])
        if isinstance(self, Workflow):
            tasks[f"{alias}__{key}"] = json.dumps(jobs)
            jobs.clear()
        return add(self, definition, alias=alias, key=key, **options)
    return task


for container in (CompositeTask, Workflow):
    container.task = recorded(container.task)
"""


def as_in_a3(entries, arm):
    """The entries of the Tasks of one arm, except for its aligner, as they would be in arm A3."""
    return {name.replace(f"HG002.{arm}", "HG002.A3"): entry.replace(f"HG002.{arm}", "HG002.A3").replace(f"HG002/{arm}", "HG002/A3")
            for name, entry in entries.items() if f"__HG002.{arm}" in name and not name.startswith("align__")}


def test_every_arm_has_the_same_reads_callers_settings_and_scorers(start):
    run = accepted(start(campaign(entry(), arms=["A1", "A2", "A3"])))
    run.write("workflow.py", f'{JOBS}\n{(EXAMPLE / "workflow.py").read_text()}\nPath("jobs.json").write_text(json.dumps(tasks))\n')
    plan, before = run.plan(), run.dependencies()
    assert [task for task in plan if ".A" not in task] == ["reset__HG002", "intake__HG002.R1", "prepare__HG002"]
    assert {task for task in plan if task.startswith("align__")} == {
        "align__HG002.A1", "align__HG002.A1/count", "align__HG002.A1/sample", "align__HG002.A1/map",
        "align__HG002.A2", "align__HG002.A2/align", "align__HG002.A2/project", "align__HG002.A3"}
    jobs = json.loads((run.path / "jobs.json").read_text())
    for arm in ("A1", "A2", "A3"):
        assert {task for task in before[f"align__HG002.{arm}"] if "/" not in task} == {"intake__HG002.R1"}
        assert {task for task in before[f"sv__HG002.{arm}"] if "/" not in task} == {f"{task}__HG002.{arm}" for task in ("align", "karyotype", "longcalld")}
        assert len(as_in_a3(plan, arm)) > 50 and as_in_a3(plan, arm) == as_in_a3(plan, "A3")
        assert len(as_in_a3(jobs, arm)) > 50 and as_in_a3(jobs, arm) == as_in_a3(jobs, "A3")
    # Only the graphs without HG002 in them are read.
    assert {name for name in GRAPHS + ARM_GRAPHS if f"/{name}" in jobs["align__HG002.A1"] + jobs["align__HG002.A2"]} == {
        "loo_vg_graph", "loo_minigraph_gfa", *ARM_GRAPHS}


def test_deepvariant_gets_the_model_of_the_pair(start):
    """The bundle, which holds the list of production, has only the newer basecall model. So the pair must come from the list of the benchmark."""
    run = accepted(start(campaign(entry())))
    assert MODEL not in TINY.read_text()
    written = json.loads((run.path / "campaign.json").read_text())["genomes"][0]["runs"][0]
    assert (written["basecall_model"], written["modified_base_model"]) == (MODEL, MODIFIED)
    run.write("workflow.py", "from gwflow_ont_benchmark import register\n\n\ndef parameters(model, **options):\n"
              "    raise ValueError(f'DeepVariant would use the model {model}')\n\n\nregister.DeepVariantParameters = parameters\n"
              + (EXAMPLE / "workflow.py").read_text())
    assert "DeepVariant would use the model ONT_R104" in run.gwflow("status", check=False).stderr


@pytest.mark.parametrize("genome, purpose, reason", [
    ("HG003", "fit", "HG003 is kept back as the test genome, so it can never be used to choose rules, thresholds, or an arm"),
    ("HG002", "test", r"HG002 is used to choose rules, thresholds, or an arm, so it says nothing about new genomes. The test genome is HG003"),
])
def test_a_genome_is_refused_for_the_other_purpose(start, genome, purpose, reason):
    run = start(campaign(entry(genome), purpose=purpose), {f"{genome}.bam": alignment(genome)})
    assert reason in refused(run)


def test_the_test_genome_can_be_measured(start):
    """HG003 has no truth of the structural variants, so only its small variants are scored, up to the last stage."""
    run = accepted(start(campaign(entry("HG003"), purpose="test"), {"HG003.bam": alignment("HG003")}))
    plan = run.plan()
    assert {f"happy__HG003.A3.{callset}" for callset in (*SMALL, *MERGED)} | {"phase_errors__HG003.A3.phased"} < plan.keys()
    assert not [task for task in plan if task.startswith(("truvari__", "overlap__", "svpg_unlimited__", "cutesv_unlimited__"))]
    assert [task for task in plan if task.startswith("error_overlap__")] == ["error_overlap__HG003.A3.small"]


def test_the_test_genome_takes_no_part_in_the_choice_of_an_arm(start):
    """Its scores in several arms would show which one is best there. Whoever saw that has nothing left to test the choice with."""
    files = {"HG003.bam": alignment("HG003")}
    several = refused(start(campaign(entry("HG003"), purpose="test", arms=["A1", "A3"]), files))
    assert "A campaign with the purpose test has one arm, the one that was chosen before, not A1 and A3" in several
    chosen = accepted(start(campaign(entry("HG003"), purpose="test", arms=["A1"]), files)).plan()
    assert "happy__HG003.A1.resolve_pass" in chosen and not [task for task in chosen if ".A3" in task]


@pytest.mark.parametrize("name", GRAPHS + ARM_GRAPHS)
def test_a_graph_that_holds_the_benchmark_genomes_is_not_used(start, bundle, name):
    """The file of production must not take the place of a missing one."""
    document = json.loads(bundle.read_text())
    document["files"][name.removeprefix("loo_")] = document["files"].pop(name)
    bundle.write_text(json.dumps(document))
    run = accepted(start(campaign(entry(), arms=["A1", "A2"])))
    assert f"it has no {name}, only " in run.gwflow("status", check=False).stderr


def test_the_test_genome_cannot_be_brought_into_the_fit_afterwards(start):
    """Neither by a manifest that somebody edits after `validate`, nor by a file under another name."""
    run = accepted(start(campaign(entry("HG003"), purpose="test"), {"HG003.bam": alignment("HG003")}))
    checked = json.loads((run.path / "campaign.json").read_text())
    run.write("campaign.json", checked | {"purpose": "fit"})
    result = run.gwflow("status", check=False)
    assert result.returncode and "HG003 is kept back as the test genome" in result.stderr
    swapped = start(campaign(entry("HG002", content=alignment("HG003"))), {"HG002.bam": alignment("HG003")})
    assert "HG002.R1: the reads are of hg003 and hg003, not of HG002" in refused(swapped)


PUBLIC_ID, PUBLIC = next((run_id, run) for run_id, run in PUBLIC_RUNS.items() if run.genome == "HG003")


@pytest.mark.parametrize("changed, reason", [
    (lambda document: document.pop("depth"), "depth"),
    (lambda document: document.pop("seed"), "seed"),
    (lambda document: document.pop("purpose"), "purpose"),
    (lambda document: document.update(depth=0), "depth must be above 0, not 0"),
    (lambda document: document["genomes"].append(document["genomes"][0]), "The genome HG002 is there more than once"),
    (lambda document: document["genomes"][0]["runs"][0].update(run_id=PUBLIC_ID), f"the run {PUBLIC_ID} is of HG003"),
    (lambda document: document["genomes"][0]["runs"][0].update(run_id=PUBLIC_ID), f"the publisher states the checksum {PUBLIC.checksum}"),
    (lambda document: document["genomes"][0]["runs"][0].update(run_id="another"), f"the file holds the run {RUN}, but the manifest says another"),
    (lambda document: document["genomes"][0]["runs"][0].update(path="missing.bam"), "missing.bam as a BAM file"),
    (lambda document: document.update(arms=["A3", "A4"]), "arms[1] must be one of A1, A2, A3, not \"A4\""),
], ids=["no depth", "no seed", "no purpose", "depth 0", "genome twice", "run of another genome", "not the published checksum", "another run", "no file", "unknown arm"])
def test_a_wrong_campaign_is_refused_with_its_reason(start, changed, reason):
    document = campaign(entry())
    changed(document)
    assert reason in refused(start(document))


@pytest.mark.parametrize("options, reason", [
    ({"model": "dna_r10.4.1_e8.2_400bps_hac@v5.0.0", "modified": MODIFIED}, "dna_r10.4.1_e8.2_400bps_hac@v5.0.0 with .* is not accepted"),
    ({"modified": None}, "with no modified-base model is not accepted"),
], ids=["another basecall model", "no modified-base model"])
def test_a_model_outside_the_list_is_refused(start, options, reason):
    content = alignment("HG002", **options)
    assert re.search(reason, refused(start(campaign(entry(content=content)), {"HG002.bam": content})))


SECOND = synthetic.run_id(2)


def delivered(run_id=RUN, count=60, group=None, **options):
    """A file as the sequencer of the laboratory writes it, with 5 kb in each read. The laboratory named the genome in its own way."""
    group = group or synthetic.read_group(run_id, sample="CONTROL-7", model=MODEL, modified=MODIFIED)
    return synthetic.ubam(synthetic.make_reads(f"{run_id} {count}", count, group, lengths=[5000] * count), group, **options)


def delivery(files, key="R1", run_id=RUN, **changed):
    """A run of a campaign with these files, whose content is given by their names."""
    return {"key": key, "run_id": run_id, "sample_id": "CONTROL-7", "files": [
        {"path": name, "format": "uCRAM" if name.endswith(".cram") else "uBAM", "sha256": hashlib.sha256(content).hexdigest()} for name, content in files.items()]} | changed


PUBLIC_HG003 = synthetic.read_group(next(run_id for run_id, run in PUBLIC_RUNS.items() if run.genome == "HG003"), sample="CONTROL-7", model=MODEL, modified=MODIFIED)


@pytest.mark.parametrize("files, changed, reason", [
    ({"a.bam": delivered()}, {"sample_id": "HG002"}, "HG002.R1 a.bam holds reads of sample CONTROL-7, but the manifest says HG002"),
    ({"a.bam": delivered()}, {"sample_id": "hg003_7"}, "HG002.R1: the sample_id hg003_7 names HG003"),
    ({"a.bam": delivered()}, {"run_id": "another"}, f"holds reads of run {RUN}, but the manifest says another"),
    ({"a.bam": delivered(), "b.bam": delivered()}, {}, "b.bam has 60 read IDs that HG002.R1 a.bam also has"),
    ({"a.bam": delivered()[:-28]}, {}, "a.bam is cut off: the end-of-file marker is missing"),
    ({"a.bam": alignment("HG002")}, {}, "a.bam is an aligned file"),
    ({"a.bam": delivered(group=PUBLIC_HG003)}, {}, "a.bam holds public reads of HG003, not of HG002"),
    ({"a.bam": delivered(count=20)}, {}, "HG002: the reads with a mean Q-score of at least 9.0 have a depth of 1.00, so they cannot be downsampled to 1.5"),
    ({"a.bam": delivered()}, {"path": "a.bam"}, "HG002.R1: give either path and checksum, for a published alignment, or sample_id and files"),
], ids=["another sample", "another genome", "another run", "a file twice", "cut off", "aligned", "public reads of another genome", "too few reads", "two kinds of run"])
def test_a_delivery_is_refused_for_what_production_or_a_job_would_refuse(start, files, changed, reason):
    genome = {"key": "HG002", "runs": [delivery(files) | changed]}
    assert reason in refused(start(campaign(genome), files))


@pytest.mark.parametrize("content, reason", [
    (delivered(group=synthetic.read_group(RUN, sample="hg002", model=MODEL, modified=MODIFIED)), "it has no alignment. Give the files of a sequencer as sample_id and files"),
    (alignment("HG002")[:-28], "it is cut off, because the end-of-file marker is missing"),
], ids=["without an alignment", "cut off"])
def test_a_published_alignment_that_the_first_job_would_refuse_is_refused_before(start, content, reason):
    assert reason in refused(start(campaign(entry(content=content)), {"HG002.bam": content}))


def test_a_damaged_truth_is_refused(start, bundle):
    """The workflow compares only the size of a file, so this is the only place where a truth with another content is found."""
    truth = bundle.with_name("benchmark_HG002_small_vcf")
    truth.write_text(truth.read_text().swapcase())
    result = validate(start(campaign(entry())))
    assert result.returncode and "benchmark_HG002_small_vcf" in result.stderr


def test_the_benchmark_takes_the_reads_that_production_refuses(start, runtime_image):
    """The reads have the form of a delivery. Only their origin gives them away, before the reset and after it."""
    run = accepted(start(campaign(entry()), images={"reset": runtime_image("gwflow-ont-giab-reset"), "intake": runtime_image("gwflow-ont-read-intake")}))
    run.run("intake__HG002.R1")
    run.wait("intake__HG002.R1")
    depth = json.loads((run.results / "HG002/reset/depth.json").read_text())
    assert (depth["genome_bases"], depth["present_depth"], depth["target_depth"]) == (GENOME_BASES, 3.0, 1.5)
    metrics = json.loads((run.results / "HG002/intake/R1/metrics.json").read_text())
    assert metrics["schema_version"] == 1
    for path, reason in (("HG002.bam", "is an aligned file"), ("results/HG002/reset/R1.bam", "holds reads taken from an alignment")):
        content = (run.path / path).read_bytes()
        found = inspect(run.path / path, format="uBAM", sha256=hashlib.sha256(content).hexdigest(), names=lambda name: None)
        assert any(problem.startswith(reason) for problem in found.problems)


def test_reads_of_the_laboratory_that_were_downsampled_are_no_delivery(start, runtime_image):
    """They never were in an alignment, so only the line in their header says that some of them are missing."""
    files = {"a.bam": delivered()}
    images = {"reset": runtime_image("gwflow-ont-giab-reset"), "intake": runtime_image("gwflow-ont-read-intake")}
    run = accepted(start(campaign({"key": "HG002", "runs": [delivery(files)]}), files, images=images))
    run.run("reset__HG002")
    run.wait("reset__HG002")
    path = run.results / "HG002/reset/R1.bam"
    assert inspect(path, format="uBAM", sha256=hashlib.sha256(path.read_bytes()).hexdigest(), names=lambda name: None).problems == ["holds reads that the benchmark downsampled"]


def test_a_mistake_in_the_site_profile_is_refused(start):
    run = accepted(start(campaign(entry())))
    site = (run.path / "site.toml").read_text()
    run.write("site.toml", site.replace("[resources.happy]", "[resources.hapy]"))
    assert "Provide resources for exactly" in run.gwflow("status", check=False).stderr


GENOME = Genome.invent(3, length=20000, spacing=300)
PERSON = Person(GENOME, "a", MALE)
IMAGES = {"reset": "giab-reset", "intake": "read-intake", "align": "minimap2", "depth": "mosdepth", "karyotype": "karyotype", "longcalld": "longcalld",
          "prepare": "score-small", "happy": "score-small", "vcfdist": "score-small", "error_overlap": "error-overlap"}


def alleles(variant):
    """Which copies of its chromosome have a variant."""
    return [int(copy[variant]) for copy in PERSON.copies[variant.chromosome]]


def write_bundle(directory, runtime_image):
    """A reference bundle of the invented genome, with the alleles of the person as the truth."""
    directory.mkdir()
    graphs = (*GRAPHS, *(f"loo_vg_graph_{name}" for name, _ in GENOME.lengths if name != "chr20"))
    truth = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             *(f"##contig=<ID={name},length={length}>" for name, length in GENOME.lengths), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
             *(f"{v.chromosome}\t{v.start + 1}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t.\tGT\t{'|'.join(map(str, alleles(v)))}"
               for v in GENOME.variants if any(alleles(v)))]
    for name, text in {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai(), "windows.bed": GENOME.windows(8000, 12000, 1000),
                       "par.bed": "chrX\t0\t1000\nchrY\t0\t1000\n", "confident.bed": GENOME.windows(6000, 14000, 8000), "part.bed": "chr1\t7000\t9000\n",
                       "truth.vcf": "\n".join([*truth, ""]), **dict.fromkeys(graphs, "Nothing that runs here reads the graphs.")}.items():
        (directory / name).write_text(text)
    in_image(runtime_image("gwflow-ont-minimap2"), directory, "minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    in_image(runtime_image("gwflow-ont-score-small"), directory, "bcftools view -O z --write-index=tbi -o truth.vcf.gz truth.vcf")
    tiny = json.loads(TINY.read_text())
    source = {"source": tiny["files"]["fasta"]["source"]}
    paths = {"fasta": "genome.fa", "fai": "genome.fa.fai", "depth_regions": "windows.bed", "par_regions": "par.bed",
             "tandem_repeats_bed": "part.bed", "genes_gff3": "part.bed", **{name: name for name in graphs},
             "benchmark_HG002_small_vcf": "truth.vcf.gz", "benchmark_HG002_small_tbi": "truth.vcf.gz.tbi", "benchmark_HG002_small_bed": "confident.bed",
             "benchmark_stratum_part": "part.bed"}
    files = {name: listed(directory / path, **source) for name, path in paths.items()} | {
        "minimap2_index": listed(directory / "genome.mmi", built_by=tiny["files"]["minimap2_index"]["built_by"])}
    path = directory / "bundle.json"
    path.write_text(json.dumps(tiny | {"files": files}))
    return path


def person_reads(run, group):
    """The reads of the person. Every second one is of the other strand."""
    complement = str.maketrans("ACGT", "TGCA")
    sequences = [bases[::-1].translate(complement) if number % 2 else bases
                 for number, (_, _, bases) in enumerate(PERSON.reads(depth=16, length=8000))]
    return [read | {"qualities": [30] * len(read["bases"])} for read in synthetic.make_reads(run, len(sequences), group, sequences=sequences)]


def published(directory, image):
    """The alignment of the reads of the person, made as the publisher makes it."""
    group = synthetic.read_group(RUN, sample="hg002", SM="hg002", model=MODEL, modified=MODIFIED)
    reads = person_reads(1, group)
    (directory / "reads.bam").write_bytes(synthetic.ubam(reads, group))
    (directory / "genome.fa").write_text(GENOME.fasta())
    in_image(image, directory, """samtools fastq -T '*' reads.bam | minimap2 -y -a -x lr:hq genome.fa - | samtools sort -o sorted.bam -
(samtools view -H sorted.bam; samtools view -H reads.bam | grep '^@RG') > header.sam
samtools reheader header.sam sorted.bam > published.bam""")
    return (directory / "published.bam").read_bytes()


CONFIDENT = [v for v in GENOME.variants if 6000 <= v.start < 14000 and any(alleles(v))]


def test_a_genome_that_the_laboratory_sequenced_reaches_its_scores(start, runtime_image, stand_in, tmp_path):
    """Two flow cells, of which the first one gave two uBAM files, and the second one a uCRAM file. A report can only quote scores of such reads."""
    groups = [synthetic.read_group(run_id, sample="CONTROL-7", model=MODEL, modified=MODIFIED) for run_id in (RUN, SECOND)]
    first, second = (reads[number::2] for number, reads in enumerate(person_reads(seed, group) for seed, group in enumerate(groups)))
    intake = runtime_image("gwflow-ont-read-intake")
    cram = subprocess.run([*samtools_command(intake), "view", "--cram", "--no-PG", "-"], input=synthetic.ubam(second, groups[1]), stdout=subprocess.PIPE, check=True).stdout
    files = {"first_1.bam": synthetic.ubam(first[::2], groups[0]), "first_2.bam": synthetic.ubam(first[1::2], groups[0]), "second.cram": cram}
    genome = {"key": "HG002", "runs": [delivery({name: files[name] for name in ("first_1.bam", "first_2.bam")}),
                                       delivery({"second.cram": cram}, key="R2", run_id=SECOND)]}
    deepvariant, needed = stand_in("gwflow-ont-deepvariant")
    images = {"deepvariant": deepvariant} | {stage: runtime_image(f"gwflow-ont-{name}") for stage, name in IMAGES.items()}
    run = accepted(start(campaign(genome, depth=20), files, images, bundle=write_bundle(tmp_path / "bundle", runtime_image), env=needed, cores=2, memory="2g"),
                   "--image", intake, "--jobs", "2")
    selected = [f"happy__HG002.A3.{caller}" for caller in SMALL]
    run.run(*selected)
    run.wait(*selected, timeout=500)
    for caller in SMALL:
        scores = json.loads((run.results / f"HG002/A3/scores/{caller}/happy/scores.json").read_text())
        assert scores["origin"]["campaign_sha256"] == hashlib.sha256((run.path / "campaign.json").read_bytes()).hexdigest()
        row, = (row for row in scores["rows"] if (row["stratum"], row["type"]) == ("all", "SNP"))
        assert [row[count] for count in ("truth_tp", "calls_tp", "truth_fn", "calls_fp")] == [len(CONFIDENT), len(CONFIDENT), 0, 0], caller


def test_a_campaign_from_the_published_alignment_to_the_comparison_of_its_scores(start, run_directory, runtime_image, stand_in, tmp_path):
    content = published(tmp_path, runtime_image("gwflow-ont-minimap2"))
    deepvariant, needed = stand_in("gwflow-ont-deepvariant")
    images = {"deepvariant": deepvariant} | {stage: runtime_image(f"gwflow-ont-{name}") for stage, name in IMAGES.items()}
    run = accepted(start(campaign(entry(content=content), depth=20), {"HG002.bam": content}, images,
                         bundle=write_bundle(tmp_path / "bundle", runtime_image), env=needed, cores=2, memory="2g"))
    selected = "error_overlap__HG002.A3.small", *(f"vcfdist__HG002.A3.{caller}" for caller in SMALL)
    run.run(*selected)
    run.wait(*selected, timeout=500)

    # Error-free reads show every variant to both callers. hap.py counts a variant once, and vcfdist once for each copy that has it.
    strata = {"all": CONFIDENT, "part": [v for v in CONFIDENT if v.chromosome == "chr1" and 7000 <= v.start < 9000]}
    known = {"happy": {name: len(variants) for name, variants in strata.items()},
             "vcfdist": {name: sum(sum(alleles(v)) for v in variants) for name, variants in strata.items()}}
    assert 0 < known["happy"]["part"] < known["vcfdist"]["part"] < known["happy"]["all"] < known["vcfdist"]["all"]
    for scorer in known:
        for caller in SMALL:
            scores = json.loads((run.results / f"HG002/A3/scores/{caller}/{scorer}/scores.json").read_text())
            assert (scores["callset"], scores["purpose"]) == (f"HG002.A3.{caller}", "fit")
            found = {row["stratum"]: [row[count] for count in ("truth_tp", "calls_tp", "truth_fn", "calls_fp")]
                     for row in scores["rows"] if row["type"] == "SNP"}
            assert found == {name: [number, number, 0, 0] for name, number in known[scorer].items()}, (scorer, caller)

    # So the two callers have no error in common, because they have none.
    pair, = json.loads((run.results / "HG002/A3/errors/small/overlap.json").read_text())["pairs"]
    assert (pair["first"], pair["second"], pair["error_modes"]) == ("HG002.A3.deepvariant", "HG002.A3.longcalld", ["pileup", "phased_consensus"])
    assert [(row["truth"], row["found_both"]) for row in pair["rows"] if row["type"] == "SNP"] == [(number, number) for number in known["happy"].values()]

    # Nobody can compare a single arm, so the same scores under another name are the second one. The comparison counts every variant again in the files of both scorers.
    for name in ("scores.json", "annotated.vcf.gz"):
        for path in (run.results / "HG002/A3/scores").glob(f"*/*/{name}"):
            copy = run.results / "HG002/A1" / path.relative_to(run.results / "HG002/A3")
            copy.parent.mkdir(parents=True, exist_ok=True)
            copy.write_bytes(path.read_bytes().replace(b"HG002.A3", b"HG002.A1"))
    run.write("campaign.json", json.loads((run.path / "campaign.json").read_text()) | {"arms": ["A1", "A3"]})
    margins = [{"strata": ["all", "part"], "types": ["SNP", "INDEL"], "sizes": ["all"], "recall": 0.5, "precision": None}]
    criteria = json.loads((EXAMPLE / "comparison/criteria.json").read_text()) | {
        "scores": [{"stage": caller, "scorer": scorer, "margins": margins} for caller in SMALL for scorer in known]}
    site = f'campaigns = ["{run.path}"]\n[workflow]\n[resources]\nmemory = "1g"\n[images]\narm_comparison = "{runtime_image("gwflow-ont-arm-comparison")}"\n'
    comparison = run_directory(EXAMPLE / "comparison", files={"criteria.json": criteria, "site.toml": site})
    comparison.run()
    comparison.wait()
    contrast, = json.loads((comparison.results / "comparison/comparison.json").read_text())["contrasts"]
    assert {(line["scorer"], line["stratum"], line["first"]["right"], line["difference"]) for line in contrast["lines"] if (line["type"], line["metric"]) == ("SNP", "recall")} == {
        (scorer, name, number, 0) for scorer, numbers in known.items() for name, number in numbers.items()}
    # A few short chromosomes have too few places for any claim.
    assert (contrast["verdict"], {line["outcome"] for line in contrast["lines"]}) == ("not_shown", {"too_few", "not_judged"})
