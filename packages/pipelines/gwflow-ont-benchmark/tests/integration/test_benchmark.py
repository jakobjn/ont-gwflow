"""What an operator sees when `validate` checks a campaign, what gwflow then plans, and the scores of a small campaign.

The tools are the real ones, except for DeepVariant, whose image is too large.
"""

import hashlib
import json
import os
import re
from pathlib import Path

import pytest
import synthetic_reads as synthetic
from gwflow_ont_read_intake import inspect
from gwflow_ont_samples import PUBLIC_RUNS
from in_image import in_image
from synthetic_sample import MALE, Genome, Person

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
    names = [f"benchmark_{genome}_small_{kind}" for genome in ("HG002", "HG003") for kind in ("vcf", "tbi", "bed")]
    for name in [*names, "benchmark_stratum_MHC", "benchmark_stratum_segdups"]:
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


GENOME = Genome.invent(3, length=20000, spacing=300)
PERSON = Person(GENOME, "a", MALE)
IMAGES = {"reset": "giab-reset", "intake": "read-intake", "align": "minimap2", "depth": "mosdepth", "karyotype": "karyotype", "longcalld": "longcalld",
          "prepare": "score-small", "happy": "score-small", "vcfdist": "score-small"}


def alleles(variant):
    """Which copies of its chromosome have a variant."""
    return [int(copy[variant]) for copy in PERSON.copies[variant.chromosome]]


def write_bundle(directory, runtime_image):
    """A reference bundle of the invented genome, with the alleles of the person as the truth."""
    directory.mkdir()
    truth = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             *(f"##contig=<ID={name},length={length}>" for name, length in GENOME.lengths), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
             *(f"{v.chromosome}\t{v.start + 1}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t.\tGT\t{'|'.join(map(str, alleles(v)))}"
               for v in GENOME.variants if any(alleles(v)))]
    for name, text in {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai(), "windows.bed": GENOME.windows(8000, 12000, 1000),
                       "par.bed": "chrX\t0\t1000\nchrY\t0\t1000\n", "confident.bed": GENOME.windows(6000, 14000, 8000), "part.bed": "chr1\t7000\t9000\n",
                       "truth.vcf": "\n".join([*truth, ""])}.items():
        (directory / name).write_text(text)
    in_image(runtime_image("gwflow-ont-minimap2"), directory, "minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    in_image(runtime_image("gwflow-ont-score-small"), directory, "bcftools view -O z --write-index=tbi -o truth.vcf.gz truth.vcf")
    tiny = json.loads(TINY.read_text())
    source = {"source": tiny["files"]["fasta"]["source"]}
    paths = {"fasta": "genome.fa", "fai": "genome.fa.fai", "depth_regions": "windows.bed", "par_regions": "par.bed",
             "benchmark_HG002_small_vcf": "truth.vcf.gz", "benchmark_HG002_small_tbi": "truth.vcf.gz.tbi", "benchmark_HG002_small_bed": "confident.bed",
             "benchmark_stratum_part": "part.bed"}
    files = {name: listed(directory / path, **source) for name, path in paths.items()} | {
        "minimap2_index": listed(directory / "genome.mmi", built_by=tiny["files"]["minimap2_index"]["built_by"])}
    path = directory / "bundle.json"
    path.write_text(json.dumps(tiny | {"files": files}))
    return path


def published(directory, image):
    """The alignment of the reads of the person, made as the publisher makes it. Every second read is of the other strand."""
    complement = str.maketrans("ACGT", "TGCA")
    sequences = [bases[::-1].translate(complement) if number % 2 else bases
                 for number, (_, _, bases) in enumerate(PERSON.reads(depth=16, length=8000))]
    group = synthetic.read_group(RUN, sample="hg002", SM="hg002", model=MODEL, modified=MODIFIED)
    reads = [read | {"qualities": [30] * len(read["bases"])} for read in synthetic.make_reads(1, len(sequences), group, sequences=sequences)]
    (directory / "reads.bam").write_bytes(synthetic.ubam(reads, group))
    (directory / "genome.fa").write_text(GENOME.fasta())
    in_image(image, directory, """samtools fastq -T '*' reads.bam | minimap2 -y -a -x lr:hq genome.fa - | samtools sort -o sorted.bam -
(samtools view -H sorted.bam; samtools view -H reads.bam | grep '^@RG') > header.sam
samtools reheader header.sam sorted.bam > published.bam""")
    return (directory / "published.bam").read_bytes()


def test_a_campaign_from_the_published_alignment_to_the_scores(start, runtime_image, stand_in, tmp_path):
    content = published(tmp_path, runtime_image("gwflow-ont-minimap2"))
    deepvariant, needed = stand_in("gwflow-ont-deepvariant")
    images = {"deepvariant": deepvariant} | {stage: runtime_image(f"gwflow-ont-{name}") for stage, name in IMAGES.items()}
    run = accepted(start(campaign(entry(content=content), depth=20), {"HG002.bam": content}, images,
                         bundle=write_bundle(tmp_path / "bundle", runtime_image), env=needed, cores=2, memory="2g"))
    run.run()
    run.wait(timeout=500)

    # Error-free reads show every variant to both callers. hap.py counts a variant once, and vcfdist once for each copy that has it.
    confident = [v for v in GENOME.variants if 6000 <= v.start < 14000 and any(alleles(v))]
    strata = {"all": confident, "part": [v for v in confident if v.chromosome == "chr1" and 7000 <= v.start < 9000]}
    known = {"happy": {name: len(variants) for name, variants in strata.items()},
             "vcfdist": {name: sum(sum(alleles(v)) for v in variants) for name, variants in strata.items()}}
    assert 0 < known["happy"]["part"] < known["vcfdist"]["part"] < known["happy"]["all"] < known["vcfdist"]["all"]
    for scorer in known:
        for caller in ("deepvariant", "longcalld"):
            scores = json.loads((run.results / f"HG002/A3/scores/{caller}/{scorer}/scores.json").read_text())
            assert (scores["callset"], scores["purpose"]) == (f"HG002.A3.{caller}", "fit")
            found = {row["stratum"]: [row[count] for count in ("truth_tp", "calls_tp", "truth_fn", "calls_fp")]
                     for row in scores["rows"] if row["type"] == "SNP"}
            assert found == {name: [number, number, 0, 0] for name, number in known[scorer].items()}, (scorer, caller)
