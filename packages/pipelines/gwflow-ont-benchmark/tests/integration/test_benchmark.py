"""What an operator sees when `validate` checks a campaign, and what gwflow then plans. Only the first two Tasks run, with the real samtools."""

import hashlib
import json
import os
import re
from pathlib import Path

import pytest
import synthetic_reads as synthetic
from gwflow_ont_read_intake import inspect
from gwflow_ont_samples import PUBLIC_RUNS

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
TINY = Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json"
MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
MODIFIED = f"{MODEL}_5mC_5hmC@v2.0.1"
RUN = synthetic.run_id(1)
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
    return {"schema_version": 1, "purpose": "fit", "depth": 1.5, "seed": 7, "genomes": list(genomes)} | changed


@pytest.fixture
def bundle(tmp_path):
    """The tiny reference bundle, with truth sets and strata that nothing reads."""
    document = json.loads(TINY.read_text())
    for file in document["files"].values():
        file["path"] = os.path.relpath(TINY.parent / file["path"], tmp_path)
    names = [f"benchmark_{genome}_small_{kind}" for genome in ("HG002", "HG003") for kind in ("vcf", "tbi", "bed")]
    for name in [*names, "benchmark_stratum_MHC", "benchmark_stratum_segdups"]:
        (tmp_path / name).write_text(name)
        document["files"][name] = {"path": name, "size": len(name), "sha256": hashlib.sha256(name.encode()).hexdigest(),
                                   "source": document["files"]["fasta"]["source"] | {"version": "a truth set"}}
    path = tmp_path / "bundle.json"
    path.write_text(json.dumps(document))
    return path


@pytest.fixture
def start(run_directory, bundle):
    """Start a run directory with a campaign and its BAM files."""
    def start(document, files=None, images=None):
        site = re.sub(r"(?m)^bundle = .*$", f'bundle = "{bundle}"', (EXAMPLE / "site.toml").read_text())
        site = re.sub(r"(?m)^cores = .*$", "cores = 1", re.sub(r"(?m)^memory = .*$", 'memory = "1g"', site))
        run = run_directory(EXAMPLE, files={"study.json": document, "site.toml": site} | (files or {"HG002.bam": alignment("HG002")}))
        images = dict.fromkeys(re.findall(r"^\[resources\.(\w+)\]", site, re.MULTILINE), run.placeholder_image()) | (images or {})
        run.write("site.toml", site + "\n[images]\n" + "".join(f'{stage} = "{image}"\n' for stage, image in images.items()))
        return run
    return start


def validate(run):
    return run.command("gwflow-ont-benchmark", "validate", "study.json", check=False)


def accepted(run):
    result = validate(run)
    assert result.returncode == 0, result.stderr
    return run


def refused(run):
    """The problems that validate reports, one for each line."""
    result = validate(run)
    assert result.returncode == 1 and "No manifest was written" in result.stderr, result.stderr
    assert not (run.path / "campaign.json").exists()
    return result.stderr


def test_the_production_tasks_are_planned_without_the_gates(start):
    second = alignment("HG002", run=synthetic.run_id(2))
    genome = entry()
    genome["runs"].append(entry(content=second, key="R2", run_id=synthetic.run_id(2), path="second.bam")["runs"][0])
    run = accepted(start(campaign(genome), {"HG002.bam": alignment("HG002"), "second.bam": second}))
    callsets = "HG002.A3.deepvariant", "HG002.A3.longcalld"
    assert run.plan() == dict.fromkeys([
        "reset__HG002", "intake__HG002.R1", "intake__HG002.R2", "align__HG002.A3", "karyotype__HG002.A3", "deepvariant__HG002.A3", "longcalld__HG002.A3",
        "prepare__HG002", *(f"{task}__{callset}" for task in ("prepare", "happy", "vcfdist") for callset in callsets)], "run")
    # One score needs both runs and the truth, but nothing of the other caller or scorer. The tiny reference has no chrX or chrY, so
    # DeepVariant does not need the karyotype here.
    preview = run.gwflow("run", "--dry-run", "happy__HG002.A3.deepvariant").stdout
    assert set(re.findall(r"^Task (\S+__\S+) ", preview, re.MULTILINE)) == {
        "reset__HG002", "intake__HG002.R1", "intake__HG002.R2", "align__HG002.A3", "deepvariant__HG002.A3",
        "prepare__HG002", "prepare__HG002.A3.deepvariant", "happy__HG002.A3.deepvariant"}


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
    run = accepted(start(campaign(entry("HG003"), purpose="test"), {"HG003.bam": alignment("HG003")}))
    assert "happy__HG003.A3.deepvariant" in run.plan()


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
], ids=["no depth", "no seed", "no purpose", "depth 0", "genome twice", "run of another genome", "not the published checksum", "another run", "no file"])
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
        problem, = found.problems
        assert problem.startswith(reason)


def test_a_mistake_in_the_site_profile_is_refused(start):
    run = accepted(start(campaign(entry())))
    site = (run.path / "site.toml").read_text()
    run.write("site.toml", site.replace("[resources.happy]", "[resources.hapy]"))
    assert "Provide resources for exactly" in run.gwflow("status", check=False).stderr
