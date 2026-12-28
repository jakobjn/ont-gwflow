"""What an operator sees when `validate` checks a delivery in a run directory, and what gwflow then plans."""

import copy
import dataclasses
import gzip
import hashlib
import json
import re
import shutil
import subprocess
from collections import Counter
from importlib.resources import files
from pathlib import Path

import pytest
import synthetic_reads as synthetic
from gwflow_ont_annotation import AnnotationParameters, AnnotationReferences
from gwflow_ont_annotation.resources import CHILDREN as ANNOTATION_CHILDREN
from gwflow_ont_gated_alignment import GateParameters
from gwflow_ont_gated_calls import GateParameters as CallGateParameters
from gwflow_ont_inheritance import CheckParameters, ComparisonParameters
from gwflow_ont_integration import IntegrationParameters
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_longphase import PhaseParameters
from gwflow_ont_production.register import STAGES
from gwflow_ont_read_intake import samtools_command
from gwflow_ont_samples import PUBLIC_RUNS
from gwflow_ont_science_profile import provisional_parameters, science_parameters
from gwflow_ont_targeted_modules import MODULES
from release_manifests import release_manifest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
GUIDE = EXAMPLE.with_name("docs") / "operating.md"
REFERENCE = Path(__file__).resolve().parents[5] / "fixtures/reference"
BUNDLE = REFERENCE / "bundles/tiny_1/bundle.json"
RUN = synthetic.run_id(1)
GROUP = synthetic.read_group(RUN)
READS = synthetic.make_reads(1, 6, GROUP)
# The Tasks of the stage `align`. The bundle of these tests lacks the files of the last two.
CHILDREN = "align", "read_qc", "karyotype", "verdict", "gate", "contamination", "depth"
WITHOUT_FILES = CHILDREN[:5]
# The Tasks of the Composite Task `calls`. Two of them are Composite Tasks too.
CALLERS = "deepvariant", "longcalld", "sv", "cnv", "counts", "verdict", "gate"
SV_CHILDREN = "sniffles2", "cutesv", "svpg", "consensus"  # The Tasks of the stage `sv`
# The files that production cannot do without, and that the bundle in fixtures/reference lacks: those of the callers of structural variants, the graph
# for the second look at the calls that do not pass, and the genes whose phase is reported
NEEDED_FILES = "tandem_repeats_bed", "minigraph_gfa", "vg_graph", "vg_distances", "vg_minimizers", "vg_zipcodes", "vg_graph_chr20", "genes_gff3"
# The chromosomes of GRCh38 with their lengths
GRCH38 = dict(zip([*(f"chr{number}" for number in range(1, 23)), "chrX", "chrY", "chrM"], (
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189,
    90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468, 156040895, 57227415, 16569), strict=True))
# The Tasks of the stage `cnv`. Spectre and its depth are off in the science profile, and the bundle of these tests has no bins for QDNAseq.
CNV_CHILDREN = "coverage", "spectre", "qdnaseq", "cnvpytor", "merge"
FAMILY_TASKS = "joint", "check", "compare"  # The Tasks of the stage `family`, which only a family has
BACKBONE_CHILDREN = "merge", "tiers", "windows", "graph", "resolve", "verdict"  # The Tasks of the stage `backbone`
BACKBONE_TABLES = BACKBONE_CHILDREN[:4]  # Those with a table in the science profile. `resolve` has the values of `tiers`.
MODULE_CHILDREN = *MODULES, "unassessed"  # The Tasks of the stage `modules`. The last one writes the result of each module that does not run.
MODULE_FILES = [name for module in MODULES.values() for name in module.files]  # The bundle in fixtures/reference has none of them.
# The Tasks of the stage `annotation`. The last one always runs, and the others are tools with a switch.
*TOOLS, _ = ANNOTATION_CHILDREN
ANNOTATION_TABLES = [*ANNOTATION_CHILDREN, *(f"candidate_ranking.{name}" for name in ("points", "consequences", "findings"))]
ANNOTATION_FILES = [field.name for field in dataclasses.fields(AnnotationReferences) if field.name not in ("fasta", "fai", "genes_gff3", "sources")]
READ_WHEN_PLANNING = {"locityper_loci": b"chr6\t29941259\t29949572\tHLA-A\n",
                      "strchive_loci": json.dumps([{"id": "HD_HTT", "gene": "HTT", "chrom": "chr4", "start_hg38": 3074876, "stop_hg38": 3074933}]).encode(),
                      "imprinted_regions": b"Chromosome\tStart\tEnd\tMethylated_allele\tName\tReference\nchr15\t24954857\t24956829\tMaternal\tSNURF\tAda,Ben,Cy\n"}
MODULES_WITHOUT_FILES = [*(name for name, module in MODULES.items() if {*module.files} <= {*NEEDED_FILES}), "unassessed"]  # The callers need the file of Severus too.
# The science profile has no repeat, because the laboratory must choose, and has modkit off, because its license allows research only.
PLANNED_MODULES = [child for child in MODULE_CHILDREN if child not in ("repeats", "modkit")]


def sample(files, key="S1", run=RUN, format="uBAM", **fields):
    """A manifest entry for one sample with one run. `files` maps each file name to its content."""
    return {
        "key": key,
        "sample_id": "LAB-1",
        "referral": {"specimen_type": "blood", "hpo_terms": ["HP:0001250"],
                     "gene_panel": None, "consent": dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], False)},
        "runs": [{"key": "R1", "run_id": run, "sequencer_software": "MinKNOW 25.09.16",
                  "basecall_model": synthetic.MODEL, "modified_base_model": synthetic.MODIFIED,
                  "files": [{"path": name, "format": format, "sha256": hashlib.sha256(content).hexdigest()}
                            for name, content in files.items()]}],
    } | fields


@pytest.fixture
def deliver(run_directory):
    """Write files, their manifest, and a site profile into a new run directory."""
    def deliver(files, *samples, families=(), **options):
        manifest = {"schema_version": 1, "samples": list(samples) or [sample(files, **options)], "families": list(families)}
        run = run_directory(EXAMPLE, files={"delivery.json": manifest, **files})
        write_site(run, write_bundle(run))
        return run
    return deliver


def write_bundle(run, names=NEEDED_FILES):
    """Copy the bundle of the fixtures into the run directory, and add files with these names. A plan reads only those in READ_WHEN_PLANNING."""
    shutil.copytree(REFERENCE, run.path / "reference", dirs_exist_ok=True)
    path = run.path / BUNDLE.relative_to(REFERENCE.parent)
    bundle = json.loads(BUNDLE.read_text())
    if "vg_graph_chr20" in names:
        names = [*names, *(f"vg_graph_{name}" for name in GRCH38 if name not in ("chrM", "chr20"))]
    for name in names:
        content = READ_WHEN_PLANNING.get(name, b"x")
        run.write(path.with_name(name), content)
        bundle["files"][name] = {"path": name, "size": len(content), "sha256": hashlib.sha256(content).hexdigest(),
                                 "source": bundle["files"]["fasta"]["source"]}
    run.write(path, bundle)
    return path


def write_site(run, bundle):
    """The example's site profile, with a bundle and images that are enough for planning."""
    example = (EXAMPLE / "site.toml").read_text()
    named = re.sub('^bundle = .*$', f'bundle = "{bundle}"', example, flags=re.MULTILINE)
    assert named != example
    image = run.placeholder_image()
    single = "intake", "deepvariant", "longcalld", "phase", "haplotag", "integration", "review", "report"
    tables = {"images": single, "images.align": CHILDREN, "images.sv": SV_CHILDREN, "images.cnv": CNV_CHILDREN, "images.calls": CALLERS[4:],
              "images.backbone": BACKBONE_CHILDREN, "images.modules": MODULE_CHILDREN, "images.family": FAMILY_TASKS, "images.annotation": ANNOTATION_CHILDREN}
    run.write("site.toml", f"{named}\n" + "".join(
        f"[{table}]\n" + "".join(f'{name} = "{image}"\n' for name in names) for table, names in tables.items()))


def validate(run, *options):
    return run.command("gwflow-ont-production", "validate", "delivery.json", "--bundle", BUNDLE, *options, check=False)


def accepted(run, *options):
    result = validate(run, *options)
    assert result.returncode == 0, result.stderr
    return json.loads((run.path / "run.json").read_text())


def refused(run, *options):
    """The problems that validate reports, one for each line."""
    result = validate(run, *options)
    assert result.returncode == 1, (result.returncode, result.stderr)
    assert not (run.path / "run.json").exists()
    *problems, summary = result.stderr.splitlines()
    assert summary.startswith(f"Refused with {len(problems)} problem"), result.stderr
    return problems


def test_a_good_delivery_gives_a_normalised_manifest(deliver):
    run = deliver({"reads.bam": synthetic.ubam(READS, GROUP)})
    delivered = json.loads((run.path / "delivery.json").read_text())
    normalised = accepted(run)
    records = normalised["samples"][0]["runs"][0].pop("records")
    assert records["count"] == 6 and records["bases"] == sum(len(read["bases"]) for read in READS)
    expected = copy.deepcopy(delivered)
    expected["samples"][0]["closed"] = False
    expected["samples"][0]["runs"][0]["files"][0]["path"] = str(run.path / "reads.bam")
    assert normalised == expected


def test_the_digest_does_not_depend_on_how_reads_are_divided_or_ordered(deliver):
    one = accepted(deliver({"all.bam": synthetic.ubam(READS, GROUP)}))
    two = accepted(deliver({"b.bam": synthetic.ubam(READS[4:], GROUP), "a.bam": synthetic.ubam(READS[:4], GROUP)}), "--jobs", 2)
    assert records(two) == records(one)


def test_the_digest_does_not_depend_on_how_a_number_is_stored(deliver):
    wider = [read | {"tags": [(name, "I" if kind in "CSi" else kind, value) for name, kind, value in read["tags"]]} for read in READS]
    files = [{"reads.bam": synthetic.ubam(reads, GROUP)} for reads in (READS, wider)]
    first, second = (accepted(deliver(file)) for file in files)
    assert files[0] != files[1] and records(first) == records(second)


@pytest.mark.parametrize("changed", [
    READS[0] | {"name": READS[0]["name"][:-1] + "x"},
    READS[0] | {"bases": "A" + READS[0]["bases"][1:] if READS[0]["bases"][0] != "A" else "C" + READS[0]["bases"][1:]},
    READS[0] | {"qualities": [READS[0]["qualities"][0] + 1, *READS[0]["qualities"][1:]]},
    READS[0] | {"tags": [("ns", "i", 1) if tag[0] == "ns" else tag for tag in READS[0]["tags"]]},
], ids=["name", "base", "quality", "tag"])
def test_the_digest_changes_with_any_part_of_a_read(deliver, changed):
    before = accepted(deliver({"reads.bam": synthetic.ubam(READS, GROUP)}))
    after = accepted(deliver({"reads.bam": synthetic.ubam([changed, *READS[1:]], GROUP)}))
    assert records(after)["digest"] != records(before)["digest"]


def records(manifest):
    return manifest["samples"][0]["runs"][0]["records"]


GOOD = synthetic.ubam(READS, GROUP)
CHR1 = [("chr1", 1000)]
OTHER_RUN = synthetic.run_id(2)
OTHER_MODEL = "dna_r10.4.1_e8.2_400bps_hac@v5.2.0"


def with_group(**fields):
    """A file whose read group differs from the manifest."""
    group = synthetic.read_group(**{"run": RUN} | fields)
    return synthetic.ubam(synthetic.make_reads(1, 6, group), group)


@pytest.mark.parametrize("content, reason", [
    (b"\x8bPOD\r\n\x1a\n" + bytes(100), "is a POD5 file"),
    (b"@read1 runid=x\nACGT\n+\nIIII\n", "is a FASTQ file"),
    (gzip.compress(b"@read1 runid=x\nACGT\n+\nIIII\n"), "is a FASTQ file"),
    (b"", "is empty"),
    (b"not a sequence file", "is not in a known format"),
    (synthetic.ubam(READS, GROUP, references=CHR1, aligned=True), "is an aligned file: its header lists reference sequences"),
    (synthetic.ubam(READS, GROUP, references=CHR1), "is an aligned file: its header lists reference sequences"),
    (synthetic.ubam(READS, GROUP, aligned=True), "is an aligned file: read .* is not marked as unaligned"),
    (GOOD[:len(GOOD) // 2], "is damaged or cut off"),
    (GOOD[:-28], "is cut off: the end-of-file marker is missing"),
    (with_group(sample="LAB-2"), "holds reads of sample LAB-2, but the manifest says LAB-1"),
    (with_group(sample=None), "does not state the sample of its reads"),
    (with_group(run=OTHER_RUN), f"holds reads of run {OTHER_RUN}, but the manifest says {RUN}"),
    (with_group(model=OTHER_MODEL), f"was basecalled with {OTHER_MODEL} with .*, which is not accepted"),
    (with_group(modified=None), ".* with no modified-base model, which is not accepted"),
    (synthetic.ubam(READS), "has no read groups"),
    (synthetic.ubam([synthetic.without_tags(READS[0], "RG"), *READS[1:]], GROUP), "has no read group .* for read"),
    (synthetic.ubam([synthetic.without_tags(READS[0], "MM", "ML"), *READS[1:]], GROUP), "lacks the methylation tags .* on read"),
    (synthetic.ubam([synthetic.without_tags(read, "ML") for read in READS], GROUP), "lacks the methylation tags .* on 6 reads"),
    (synthetic.ubam([synthetic.without_tags(READS[0], "qs"), *READS[1:]], GROUP), f"lacks the mean Q-score qs:f on read {READS[0]['name']}"),
    (synthetic.ubam([synthetic.with_quality(read, float("nan")) for read in READS], GROUP), "lacks the mean Q-score qs:f on 6 reads"),
    (synthetic.ubam([*READS, READS[2]], GROUP), f"has 1 read ID more than once, for example {READS[2]['name']}"),
    (synthetic.ubam(READS, GROUP, "@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -ax lr:hq genome.fa"), "holds reads taken from an alignment: .* names minimap2"),
    (synthetic.ubam([READS[0] | {"tags": [*READS[0]["tags"], ("tp", "A", b"P")]}, *READS[1:]], GROUP),
     f"holds reads taken from an alignment: read {READS[0]['name']} has the tag tp"),
], ids=["POD5", "FASTQ", "gzipped FASTQ", "empty", "unknown", "aligned",
        "unaligned reads of an alignment", "aligned without references", "cut in the middle", "cut between blocks",
        "other sample", "no sample", "other run", "other model", "no modified-base model", "no read groups", "read without group",
        "one read without methylation", "all reads without ML", "read without Q-score", "Q-scores that are not a number", "duplicate read", "program that aligns",
        "tag of an aligner"])
def test_a_file_is_refused_with_its_reason(deliver, content, reason):
    problem, = refused(deliver({"reads.bam": content}))
    assert re.fullmatch(rf"S1\.R1 reads\.bam {reason}.*", problem), problem


def test_an_alignment_that_was_reset_is_refused(deliver, image):
    """samtools removes the reference sequences, so the file looks as if the sequencer had written it, except for its history."""
    aligned = synthetic.ubam(READS, GROUP, references=CHR1, aligned=True)
    reset = subprocess.run([*samtools_command(image), "reset", "--output-fmt", "BAM", "-"], input=aligned, stdout=subprocess.PIPE, check=True).stdout
    problem, = refused(deliver({"reads.bam": reset}))
    assert problem == "S1.R1 reads.bam holds reads taken from an alignment: its header names samtools reset. Deliver the unaligned reads that the sequencer wrote"


def test_a_public_run_is_refused_whatever_its_header_says(deliver):
    """Someone can remove every trace of the alignment. The run ID stays, because the manifest must state the same one."""
    for run, public in PUBLIC_RUNS.items():
        problem, = refused(deliver({"reads.bam": with_group(run=run)}, run=run))
        assert problem.startswith(f"S1.R1 reads.bam holds public reads of {public.genome}, which only the benchmark uses"), problem
    assert {public.genome for public in PUBLIC_RUNS.values()} == {f"HG00{number}" for number in range(1, 8)}


def test_a_missing_file_is_refused(deliver):
    run = deliver({"reads.bam": GOOD})
    (run.path / "reads.bam").unlink()
    assert refused(run) == ["S1.R1 reads.bam cannot be read: No such file or directory"]


def test_a_checksum_mismatch_is_refused(deliver):
    run = deliver({"reads.bam": GOOD})
    changed = synthetic.ubam(READS[:5], GROUP)
    run.write("reads.bam", changed)
    problem, = refused(run)
    assert problem == (f"S1.R1 reads.bam has the SHA-256 checksum {hashlib.sha256(changed).hexdigest()}, "
                       f"but the manifest says {hashlib.sha256(GOOD).hexdigest()}")


def test_a_model_outside_the_accepted_list_is_refused_by_name(deliver):
    group = synthetic.read_group(RUN, model=OTHER_MODEL)
    files = {"reads.bam": synthetic.ubam(synthetic.make_reads(1, 6, group), group)}
    entry = sample(files)
    entry["runs"][0]["basecall_model"] = OTHER_MODEL
    problem, = refused(deliver(files, entry))
    assert problem.startswith(f"S1.R1: {OTHER_MODEL} with {synthetic.MODIFIED} is not accepted. Accepted: {synthetic.MODEL}")


def test_a_run_delivered_twice_is_refused(deliver):
    files = {"first.bam": GOOD, "again.bam": synthetic.ubam(READS[::-1], GROUP)}
    problem, = refused(deliver(files), "--jobs", 2)
    assert problem.startswith("S1.R1 again.bam has 6 read IDs that S1.R1 first.bam also has, for example ")


def test_mixed_barcodes_are_refused(deliver):
    groups = [synthetic.read_group(RUN, SM=barcode) for barcode in ("barcode01", "barcode02")]
    files = {f"{number}.bam": synthetic.ubam(synthetic.make_reads(number, 2, group), group) for number, group in enumerate(groups)}
    assert refused(deliver(files)) == ["S1: the files come from different barcodes: barcode01, barcode02"]


def test_every_problem_is_reported_in_one_pass(deliver):
    first = sample({"pod.bam": b"\x8bPOD\r\n\x1a\n", "good.bam": GOOD, "cut.bam": GOOD[:-28]})
    del first["runs"][0]["sequencer_software"]
    group = synthetic.read_group(OTHER_RUN, sample="LAB-3")
    other = synthetic.ubam([*synthetic.make_reads(2, 3, group), READS[0]], group, GROUP)
    second = sample({"other.bam": other}, key="S 2", run=OTHER_RUN, sample_id="LAB-2")
    run = deliver({"pod.bam": b"\x8bPOD\r\n\x1a\n", "good.bam": GOOD, "cut.bam": GOOD[:-28], "other.bam": other}, first, second)
    problems = refused(run, "--jobs", 2)
    expected = [
        r"samples\[0\]\.runs\[0\] lacks sequencer_software",
        r"samples\[1\]\.key has the invalid value \"S 2\"\. An Instance key .*",
        r"S1\.R1 pod\.bam is a POD5 file, .*",
        r"S1\.R1 cut\.bam is cut off: the end-of-file marker is missing",
        r"S 2\.R1 other\.bam holds reads of sample LAB-3, but the manifest says LAB-2",
        rf"S 2\.R1 other\.bam holds reads of sample LAB-1, but the manifest says LAB-2",
        rf"S 2\.R1 other\.bam holds reads of run {RUN}, but the manifest says {OTHER_RUN}",
        r"S1\.R1 cut\.bam has 6 read IDs that S1\.R1 good\.bam also has, .*",
        r"S 2\.R1 other\.bam has 1 read ID that S1\.R1 good\.bam also has, .*",
    ]
    assert len(problems) == len(expected) and all(map(re.fullmatch, expected, problems)), "\n".join(problems)


def changed(entry, **fields):
    return copy.deepcopy(entry) | fields


ENTRY = sample({"reads.bam": GOOD})
RUN_ENTRY = ENTRY["runs"][0]
FILE_ENTRY = RUN_ENTRY["files"][0]
RELATIVES = [changed(ENTRY, key=f"S{number}", sample_id=f"LAB-{number}", closed=True, runs=[changed(RUN_ENTRY, run_id=synthetic.run_id(number), files=[changed(FILE_ENTRY, path=f"{number}.bam")])])
             for number in (2, 3)]


@pytest.mark.parametrize("manifest, reason", [
    ({"samples": [ENTRY]}, "The document lacks schema_version"),
    ({"schema_version": 2, "samples": [ENTRY]}, "schema_version must be 1, not 2"),
    ([], "The document must be of type object, not []"),
    ({"schema_version": 1, "samples": []}, "samples must not be empty"),
    ([changed(ENTRY, key="S" * 25)], "samples[0].key has 25 characters, more than the 24 allowed"),
    ([changed(ENTRY, key="S1.A3")], 'samples[0].key has the invalid value "S1.A3"'),
    ([changed(ENTRY, key="S1\n")], 'samples[0].key has the invalid value "S1\\n"'),
    ([changed(ENTRY, runs=[changed(RUN_ENTRY, key="R12345678")])], "samples[0].runs[0].key has 9 characters, more than the 8"),
    ([changed(ENTRY, closed="yes")], 'samples[0].closed must be of type boolean, not "yes"'),
    ([changed(ENTRY, note="x")], "samples[0] has the unknown field note"),
    ([changed(ENTRY, referral=changed(ENTRY["referral"], sex="female"))], "samples[0].referral has the unknown field sex"),
    ([changed(ENTRY, referral=changed(ENTRY["referral"], affected=True))], "samples[0].referral has the unknown field affected"),
    ([changed(ENTRY, referral=changed(ENTRY["referral"], hpo_terms=["HP:1"]))], 'samples[0].referral.hpo_terms[0] has the invalid'),
    ([changed(ENTRY, runs=[changed(RUN_ENTRY, files=[changed(FILE_ENTRY, format="POD5")])])],
     "samples[0].runs[0].files[0].format must be one of uBAM, uCRAM"),
    ([ENTRY, changed(ENTRY, sample_id="LAB-2", runs=[changed(RUN_ENTRY, run_id=OTHER_RUN, files=[changed(FILE_ENTRY, path="b.bam")])])],
     "The sample key S1 is used 2 times"),
    ([ENTRY, changed(ENTRY, key="S2")], "The sample ID LAB-1 is used 2 times"),
    ([changed(ENTRY, runs=[RUN_ENTRY, changed(RUN_ENTRY, key="R2")])], f"The run ID {RUN} is used 2 times"),
    ([changed(ENTRY, runs=[changed(RUN_ENTRY, files=[FILE_ENTRY, FILE_ENTRY])])], "The file path reads.bam is used 2 times"),
    ([changed(ENTRY, runs=[RUN_ENTRY, changed(RUN_ENTRY, key="R2", basecall_model=OTHER_MODEL)])], "Sample S1 has runs with different"),
    ({"schema_version": 1, "samples": [ENTRY], "families": [{"key": "F1", "proband": "S1", "mother": "S9"}]},
     "Family F1 names S9, which is not the key of a sample"),
    ({"schema_version": 1, "samples": [ENTRY], "families": [{"key": "F1", "proband": "S1"}]},
     "Family F1 needs a proband and at least one parent"),
    ({"schema_version": 1, "samples": [ENTRY, *RELATIVES], "families": [{"key": "F1", "proband": "S1", "mother": "S2"}, {"key": "F2", "proband": "S1", "father": "S3"}]},
     "Sample S1 is the proband of 2 families: F1, F2"),
    ({"schema_version": 1, "samples": [ENTRY, *RELATIVES], "families": [{"key": "F1", "proband": "S1", "mother": "S2"}, {"key": "F2", "proband": "S3", "father": "S2"}]},
     "Sample S2 is a mother in one family and a father in another one: F1, F2"),
    ("{", "delivery.json is not valid JSON"),
], ids=["no version", "other version", "not an object", "no samples", "long key", "key with a dot", "key with a line break", "long run key",
        "closed", "unknown field", "sex", "affected status", "HPO term", "format", "sample key twice",
        "sample ID twice", "run twice", "file twice", "mixed models", "unknown family member", "family without parents",
        "proband of two families", "mother and father", "not JSON"])
def test_a_wrong_manifest_is_refused_with_its_reason(deliver, manifest, reason):
    run = deliver({"reads.bam": GOOD})
    is_samples = isinstance(manifest, list) and manifest
    run.write("delivery.json", {"schema_version": 1, "samples": manifest} if is_samples else
              manifest if isinstance(manifest, str) else json.dumps(manifest))
    problems = refused(run)
    assert any(problem.startswith(reason) for problem in problems), "\n".join(problems)


def test_a_refusal_leaves_an_earlier_manifest_unchanged(deliver):
    run = deliver({"reads.bam": GOOD})
    before = accepted(run)
    run.write("reads.bam", GOOD[:-28])
    result = validate(run)
    assert result.returncode == 1 and "run.json from an earlier check was not changed" in result.stderr
    assert json.loads((run.path / "run.json").read_text()) == before


@pytest.mark.parametrize("umask, mode", [("002", 0o660), ("022", 0o640), ("077", 0o600)])
def test_the_manifest_is_never_readable_by_every_user(deliver, umask, mode):
    run = deliver({"reads.bam": GOOD})
    command = f"umask {umask} && gwflow-ont-production validate delivery.json --bundle {BUNDLE}"
    manifest = run.path / "run.json"
    run.command("bash", "-c", command)
    assert oct(manifest.stat().st_mode & 0o777) == oct(mode)
    manifest.chmod(0o666)
    run.command("bash", "-c", command)
    assert oct(manifest.stat().st_mode & 0o777) == oct(mode)
    assert not list(run.path.glob(".run.json*"))


def test_closed_samples_are_not_read(deliver):
    second = sample({"gone.bam": b""}, key="S2", run=OTHER_RUN, sample_id="LAB-2", closed=True)
    run = deliver({"reads.bam": GOOD}, ENTRY, second)
    normalised = accepted(run)
    assert normalised["samples"][1]["closed"] and "records" not in normalised["samples"][1]["runs"][0]


def test_wrong_use_is_not_reported_as_a_refusal(deliver):
    run = deliver({"reads.bam": GOOD})
    assert run.command("gwflow-ont-production", "validate", "delivery.json", check=False).returncode == 2
    result = validate(run, "--output", "missing/run.json")
    assert result.returncode == 2 and "missing is not a directory" in result.stderr
    run.write("bundle.json", {})
    result = validate(run, "--bundle", "bundle.json")
    assert result.returncode == 2 and "schema_version is missing" in result.stderr


def test_a_changed_reference_bundle_is_not_used(deliver):
    run = deliver({"reads.bam": GOOD})
    index = run.path / "reference/indexes/tiny_1/genome.fa.fai"
    run.write(index, index.read_bytes().replace(b"chr", b"CHR"))
    result = validate(run, "--bundle", "reference/bundles/tiny_1/bundle.json")
    assert result.returncode == 2 and "genome.fa.fai has the SHA-256" in result.stderr
    assert not (run.path / "run.json").exists()


def test_only_the_open_samples_of_an_accepted_delivery_are_planned(deliver):
    second = sample({"gone.bam": b""}, key="S2", run=OTHER_RUN, sample_id="LAB-2", closed=True)
    run = deliver({"reads.bam": GOOD}, ENTRY, second)
    accepted(run)
    assert run.plan() == dict.fromkeys(["intake__S1.R1", *aligned("S1"), *called("S1")], "run")


def aligned(key, children=WITHOUT_FILES):
    """The names of the Composite Task `align` of a sample and of its children."""
    name = f"align__{key}.A3"
    return [name, *(f"{name}/{child}" for child in children)]


def called(key, cnv_children=("merge",), module_children=MODULES_WITHOUT_FILES, tools=("vep",)):
    """The names of the Tasks that call and judge the variants of a sample, and of those after them: the merge, the phase, the modules, the integration, the annotation, and the review."""
    name, backbone, modules, annotation = f"calls__{key}.A3", f"backbone__{key}.A3", f"modules__{key}.A3", f"annotation__{key}.A3"
    return [f"review__{key}.A3", f"integration__{key}.A3", f"phase__{key}.A3", f"haplotag__{key}.A3", backbone, *(f"{backbone}/{child}" for child in BACKBONE_CHILDREN), name, *(f"{name}/{child}" for child in CALLERS), *(f"{name}/sv/{child}" for child in SV_CHILDREN),
            *(f"{name}/cnv/{child}" for child in cnv_children), modules, *(f"{modules}/{child}" for child in module_children),
            annotation, *(f"{annotation}/{child}" for child in (*tools, "candidate_ranking"))]


def with_panels(run):
    """Give the run a bundle that has files for every check, caller, and module."""
    write_site(run, write_bundle(run, (*NEEDED_FILES, "contamination_ud", "contamination_mu", "contamination_bed", "depth_regions", "qdnaseq_bins",
                                       "par_regions", *MODULE_FILES, *ANNOTATION_FILES)))


def with_chromosomes(run):
    """The same, with the chromosomes of GRCh38. They decide how many jobs a sample has."""
    with_panels(run)
    path = run.path / BUNDLE.relative_to(REFERENCE.parent)
    bundle = json.loads(path.read_text())
    index = "".join(f"{name}\t{length}\t6\t60\t61\n" for name, length in GRCH38.items())
    run.write(path.with_name("whole.fa.fai"), index)
    bundle["files"]["fai"] |= {"path": "whole.fa.fai", "size": len(index)}
    run.write(path, bundle)


def test_a_check_a_caller_or_a_module_is_planned_only_if_the_bundle_has_its_files(deliver):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    assert run.plan().keys() == {"intake__S1.R1", *aligned("S1"), *called("S1")}
    with_panels(run)
    # Spectre is off in the science profile, because its license is not cleared for clinical use.
    assert run.plan().keys() == {"intake__S1.R1", *aligned("S1", CHILDREN), *called("S1", ["qdnaseq", "cnvpytor", "merge"], PLANNED_MODULES, ["vep", "known_variants"])}


def with_science_parameters(run, **changes):
    """Change values of the science profile, by stage."""
    run.write("workflow.py", "from gwflow_ont_production import register\n\nreleased = register.science_parameters\n"
              f"register.science_parameters = lambda stage: released(stage) | {changes!r}.get(stage, {{}})\n"
              + (EXAMPLE / "workflow.py").read_text())


def test_spectre_would_use_the_small_variants_of_deepvariant(deliver):
    """The science profile is part of the package, so the workflow file of this run changes it."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    with_panels(run)
    with_science_parameters(run, cnv={"with_spectre": True})
    dependencies = run.dependencies()
    assert dependencies["calls__S1.A3/cnv/spectre"] == {"calls__S1.A3/cnv/coverage", "calls__S1.A3/deepvariant"}
    assert set(called("S1", CNV_CHILDREN)) <= dependencies.keys()


def test_every_later_task_of_a_sample_depends_on_both_gates(deliver):
    """A Task that reads a callset, such as the merge, must take it from the Composite Task `calls`. Then it never runs after a stop."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    with_panels(run)
    dependencies = run.dependencies()
    before = {"intake__S1.R1"}
    callers = [name for name in called("S1", ["qdnaseq", "cnvpytor", "merge"]) if name.startswith("calls__")]
    for gate, judged in ("align__S1.A3", aligned("S1", CHILDREN)), ("calls__S1.A3", callers):
        inside = {name for name in dependencies if name == gate or name.startswith(f"{gate}/")}
        assert inside == set(judged) and dependencies[gate] >= {name for name in inside if name.count("/") == 1}
        later = dependencies.keys() - before - inside
        assert "review__S1.A3" in later
        for name in later:
            assert gate in upstream(dependencies, name), f"{name} can run although {gate} stopped the sample"
            assert not dependencies[name] & (inside - {gate}), f"{name} does not wait for {gate}"
        before |= inside
    whole = {name for name in dependencies if "/" not in name} - {"intake__S1.R1", "review__S1.A3"}
    assert dependencies["review__S1.A3"] == whole == {
        "align__S1.A3", "calls__S1.A3", "backbone__S1.A3", "phase__S1.A3", "haplotag__S1.A3", "modules__S1.A3", "integration__S1.A3",
        "annotation__S1.A3"}, "The reviewers must know of every result"
    # The karyotype says how many copies of chrX and chrY to expect.
    assert dependencies["backbone__S1.A3/merge"] == {"calls__S1.A3", "align__S1.A3"}
    backbone = "backbone__S1.A3"
    assert dependencies[f"{backbone}/tiers"] == {"calls__S1.A3", f"{backbone}/merge"}
    # The second look at the calls that do not pass, and the tiers again
    assert dependencies[f"{backbone}/windows"] == {f"{backbone}/tiers"}
    assert dependencies[f"{backbone}/graph"] == {"align__S1.A3", f"{backbone}/tiers", f"{backbone}/windows"}
    assert dependencies[f"{backbone}/resolve"] == {"calls__S1.A3", f"{backbone}/merge", f"{backbone}/graph"}
    assert dependencies[f"{backbone}/verdict"] == {f"{backbone}/windows", f"{backbone}/graph"}
    # The variants are phased once, after all callers and the second look. The reads get the haplotypes of that phase, and not of another one.
    assert dependencies["phase__S1.A3"] == {"align__S1.A3", backbone}
    assert dependencies["haplotag__S1.A3"] == {"align__S1.A3", "phase__S1.A3"}
    # The last callset has everything that was found, and needs all of it.
    assert dependencies["integration__S1.A3"] == {"align__S1.A3", "calls__S1.A3", "backbone__S1.A3", "phase__S1.A3", "modules__S1.A3"}
    # The annotation reads nothing else, so it cannot take a variant from an earlier callset.
    assert dependencies["annotation__S1.A3/vep"] == dependencies["annotation__S1.A3/known_variants"] == {"integration__S1.A3"}


def test_a_module_that_crashes_stops_what_comes_after_the_modules(deliver):
    """The results of the modules are complete only together. The modules read the reads with haplotypes and the phased callset, and no other ones."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    with_panels(run)
    dependencies = run.dependencies()
    modules = "modules__S1.A3"
    children = {f"{modules}/{child}" for child in PLANNED_MODULES}
    assert children <= dependencies[modules]
    later = {name for name in dependencies if children <= upstream(dependencies, name)} - {modules}
    assert {name for name in later if "/" not in name} == {"integration__S1.A3", "annotation__S1.A3", "review__S1.A3"}
    assert dependencies[f"{modules}/locityper"] == {"align__S1.A3", "haplotag__S1.A3"}
    assert dependencies[f"{modules}/mitoscope"] == dependencies[f"{modules}/parakit"] == {"haplotag__S1.A3"}
    assert dependencies[f"{modules}/homozygosity"] == {"align__S1.A3", "calls__S1.A3", "phase__S1.A3"}
    assert dependencies[f"{modules}/severus"] == {"align__S1.A3", "phase__S1.A3"}, "Severus reads the haplotypes without their phase set, so it gets the reads without them"
    assert dependencies[f"{modules}/unassessed"] == {"phase__S1.A3"}, "A stopped sample would get results that say what was not assessed"


def test_a_laboratory_can_choose_repeats_and_use_modkit_for_research(deliver):
    """Both need a new release of the science profile, so the workflow file of this run changes it."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    with_panels(run)
    released = science_parameters("modules")
    with_science_parameters(run, modules={"with_modkit": True, "repeats": released["repeats"] | {"loci": ["HD_HTT"]}})
    dependencies = run.dependencies()
    assert set(called("S1", ["qdnaseq", "cnvpytor", "merge"], MODULE_CHILDREN)) <= dependencies.keys()
    for module in ("repeats", "modkit"):
        assert dependencies[f"modules__S1.A3/{module}"] == {"align__S1.A3", "haplotag__S1.A3"}


def test_a_laboratory_can_use_every_tool_of_the_annotation_once_the_licenses_are_clear(deliver):
    """That needs a new release of the science profile, so the workflow file of this run changes it."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    with_panels(run)
    with_science_parameters(run, annotation={f"with_{tool}": True for tool in TOOLS})
    dependencies = run.dependencies()
    assert set(called("S1", ["qdnaseq", "cnvpytor", "merge"], PLANNED_MODULES, TOOLS)) == dependencies.keys() - {"intake__S1.R1", *aligned("S1", CHILDREN)}
    tools = {f"annotation__S1.A3/{tool}" for tool in TOOLS}
    assert dependencies["annotation__S1.A3/candidate_ranking"] == {"integration__S1.A3", *tools}


def test_the_annotation_and_the_review_read_the_referral_from_closed_files_that_always_fit_the_manifest(deliver):
    """Other users can read a command, so the symptoms are in none. The file follows `run.json`, so nobody ranks the candidates with symptoms that were corrected."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    run.plan()
    path = run.path / "referrals/S1.json"
    assert json.loads(path.read_text()) == {"hpo_terms": ["HP:0001250"], "gene_panel": None}
    assert not path.stat().st_mode & 0o007
    written = path.stat()
    run.plan()
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (written.st_ino, written.st_mtime_ns), "A file that is written again would make gwflow repeat the annotation"

    manifest = json.loads((run.path / "run.json").read_text())
    manifest["samples"][0]["referral"] |= {"hpo_terms": ["HP:0001263"], "gene_panel": "epilepsy"}
    run.write("run.json", manifest)
    run.plan()
    assert json.loads(path.read_text()) == {"hpo_terms": ["HP:0001263"], "gene_panel": "epilepsy"} and not path.stat().st_mode & 0o007

    # The reviewers need the consent and the kind of sample too. A change of them must not repeat the annotation, so they are in another file.
    written, manifest["samples"][0]["referral"]["consent"]["secondary_findings"] = path.stat(), True
    run.write("run.json", manifest)
    run.plan()
    review = path.with_name("S1.review.json")
    assert json.loads(review.read_text()) == manifest["samples"][0]["referral"] and not review.stat().st_mode & 0o007
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (written.st_ino, written.st_mtime_ns)
    assert {other.name for other in path.parent.iterdir()} == {"S1.json", "S1.review.json"}


@pytest.fixture
def relatives(deliver):
    """Plan samples with an accepted delivery. `closed` names those that the operator has closed since."""
    def relatives(number, *families, closed=()):
        content = {f"S{person}": synthetic.ubam(synthetic.make_reads(person, 2, group := synthetic.read_group(synthetic.run_id(person), sample=f"LAB-{person}")), group) for person in range(1, number + 1)}
        samples = [sample({f"{key}.bam": reads}, key=key, run=synthetic.run_id(int(key[1:])), sample_id=f"LAB-{key[1:]}") for key, reads in content.items()]
        run = deliver({f"{key}.bam": reads for key, reads in content.items()}, *samples, families=families)
        accepted(run)
        change_samples(run, **{key: {"closed": True} for key in closed})
        return run
    return relatives


def change_samples(run, **changes):
    manifest = json.loads((run.path / "run.json").read_text())
    for entry in manifest["samples"]:
        entry |= changes.get(entry["key"], {})
    run.write("run.json", manifest)


def of_families(dependencies):
    return {name: needed for name, needed in dependencies.items() if name.startswith("family_")}


F1 = {"key": "F1", "proband": "S1", "mother": "S2", "father": "S3"}


def test_only_the_families_in_the_manifest_are_compared(relatives):
    run = relatives(4, F1)
    with_panels(run)
    dependencies = run.dependencies()
    finished = {f"{task}__{key}.A3" for task in ("integration", "haplotag") for key in ("S1", "S2", "S3")}
    assert of_families(dependencies) == {
        "family_joint__F1.A3": {f"calls__{key}.A3" for key in ("S1", "S2", "S3")}, "family_check__F1.A3": {f"integration__{key}.A3" for key in ("S1", "S2", "S3")},
        "family_compare__S1.A3": finished | {"family_joint__F1.A3", "family_check__F1.A3"}}
    # The reviewers of the child see the comparison, but not that the laboratory has a check. Nobody else sees anything of the family.
    assert {name for name in dependencies if any(needed.startswith("family_") for needed in dependencies[name])} == {
        "family_compare__S1.A3", "annotation__S1.A3", "annotation__S1.A3/candidate_ranking", "review__S1.A3"}
    assert dependencies["annotation__S1.A3/vep"] == {"integration__S1.A3"}, "The other tools need no parent"
    # They also see the reads of both parents beside a variant that can be new.
    assert {name for name in dependencies["review__S1.A3"] if name.startswith("family_") or "S1" not in name} == {"family_compare__S1.A3", "haplotag__S2.A3", "haplotag__S3.A3"}
    run.write("run.json", json.loads((run.path / "run.json").read_text()) | {"families": []})
    assert of_families(run.dependencies()) == {}


def test_a_parent_can_be_the_child_of_another_family_and_have_two_children(relatives):
    run = relatives(5, F1, {"key": "F2", "proband": "S4", "mother": "S2", "father": "S3"}, {"key": "F3", "proband": "S2", "mother": "S5"})
    planned = of_families(run.dependencies())
    assert planned.keys() == {f"family_{task}" for task in ("joint__F1.A3", "check__F1.A3", "compare__S1.A3", "joint__F2.A3", "check__F2.A3", "compare__S4.A3", "joint__F3.A3", "check__F3.A3", "compare__S2.A3")}
    assert planned["family_check__F3.A3"] == {"integration__S2.A3", "integration__S5.A3"}


def says_of_parents(run):
    path = run.path / "referrals/S1.parents.json"
    assert not path.stat().st_mode & 0o007, "Other users can read the consent of a parent"
    return json.loads(path.read_text())


def test_a_closed_parent_is_not_compared_and_the_child_is_told_why(relatives):
    """The operator closes a sample that a gate stopped. The child waits as long as the parent is open, because a missing comparison must not look like one that found nothing."""
    run = relatives(3, F1, closed=["S3"])
    planned = of_families(run.dependencies())
    assert planned["family_check__F1.A3"] == {"integration__S1.A3", "integration__S2.A3"} and not any("S3" in name for needed in planned.values() for name in needed)
    assert says_of_parents(run) == {"mother": {"secondary_findings": False}, "father": {"cause": "closed"}}
    run.write("results/S3/A3/verdict/verdict.json", {"outcome": "stop"})
    run.plan()
    assert says_of_parents(run)["father"] == {"cause": "stopped"}

    change_samples(run, S2={"closed": True})
    assert of_families(run.dependencies()) == {"family_compare__S1.A3": {"integration__S1.A3"}}
    assert says_of_parents(run) == {"mother": {"cause": "closed"}, "father": {"cause": "stopped"}}
    run.write("run.json", json.loads((run.path / "run.json").read_text()) | {"families": [{"key": "F1", "proband": "S1", "mother": "S2"}]})
    run.plan()
    assert says_of_parents(run)["father"] == {"cause": "not_listed"}


def test_nothing_is_compared_for_a_closed_child(relatives):
    run = relatives(3, F1, closed=["S1"])
    dependencies = run.dependencies()
    assert of_families(dependencies) == {} and "integration__S2.A3" in dependencies and not (run.path / "referrals/S1.parents.json").exists()


def messages(run):
    """What the pipeline itself tells the operator with every gwflow command."""
    return run.command("python", "-c", "import workflow").stderr.splitlines()


def stopped(run, key, verdict):
    """What the operator reads about an open sample after a gate stopped it."""
    return (f"A quality gate stopped {key}.A3, and it is still open. Read {run.results}/{key}/A3/{verdict}/verdict.json. Close the sample in run.json, or add a run to it. "
            "Otherwise, the next `gwflow run` can end early for every sample.")


def test_the_operator_learns_which_open_sample_a_gate_has_stopped(relatives):
    """Its gate fails again in every run. If that happens while `gwflow run` submits, no sample gets the rest of its jobs."""
    run = relatives(3)
    run.write("results/S1/A3/verdict/verdict.json", {"outcome": "flag"})
    assert messages(run) == []
    run.write("results/S2/A3/calls/verdict/verdict.json", {"outcome": "stop", "checks": [{"metric": "snvs", "value": 12345}]})
    run.write("results/S3/A3/verdict/verdict.json", {"outcome": "stop"})
    assert messages(run) == [stopped(run, "S2", "calls/verdict"), stopped(run, "S3", "verdict")]
    # New reads of S2 were stopped at the first gate. The second verdict is still that of the old reads.
    run.write("results/S2/A3/verdict/verdict.json", {"outcome": "stop"})
    assert messages(run) == [stopped(run, "S2", "verdict"), stopped(run, "S3", "verdict")]
    change_samples(run, S2={"closed": True})
    run.write("results/S1/A3/verdict/verdict.json", "cut off")
    assert messages(run) == [stopped(run, "S3", "verdict")], "A verdict that cannot be read must not stop the others"
    assert stopped(run, "S3", "verdict") in run.gwflow("status", check=False).stderr.splitlines(), "gwflow hides it"


def test_the_operator_learns_which_sample_waits_and_nothing_about_the_family(relatives):
    run = relatives(3, F1)
    assert messages(run) == [], "At the start, no sample is finished"
    run.write("results/S2/A3/calls/verdict/verdict.json", {"outcome": "stop"})
    run.write("results/S1/A3/integration/integrated.vcf.gz", "unused")
    run.write("results/families/F1/A3/check/check.json", {"outcome": "does_not_fit"})
    assert messages(run) == [stopped(run, "S2", "calls/verdict"), "S1.A3 waits for S2.A3: stopped by a quality gate", "S1.A3 waits for S3.A3: not finished"]
    # A closed parent holds up nobody. Neither does an open one, if the child itself was stopped.
    change_samples(run, S2={"closed": True})
    assert messages(run) == ["S1.A3 waits for S3.A3: not finished"]
    run.write("results/S1/A3/verdict/verdict.json", {"outcome": "stop"})
    assert messages(run) == [stopped(run, "S1", "verdict")]


def commands(run):
    """The command of every job. Other users can read it."""
    script = "import json, workflow; print(json.dumps({name: str(target.spec) for name, target in workflow.gwf.targets.items()}))"
    return json.loads(run.command("python", "-c", script).stdout.splitlines()[-1])


def test_no_command_has_the_consent_of_a_parent_or_why_one_is_not_compared(relatives):
    run = relatives(3, F1, closed=["S3"])
    before, inputs = commands(run), says_of_parents(run)
    assert len(before) > 100 and any("family_compare" in name for name in before)
    consent = dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], True)
    change_samples(run, S2={"referral": {"specimen_type": "blood", "hpo_terms": [], "gene_panel": None, "consent": consent}})
    run.write("results/S3/A3/verdict/verdict.json", {"outcome": "stop"})
    after = commands(run)
    assert before == after and says_of_parents(run) == {"mother": {"secondary_findings": True}, "father": {"cause": "stopped"}} != inputs


def test_a_new_stage_has_to_say_how_the_reviewers_see_it():
    """Without this, a reader takes a new kind of variant for one that was not found. Everything in the first list is in the integrated callset, or the callset says why not. test_run.py checks that it has all of it."""
    integrated = {"deepvariant", "longcalld", "sv", "cnv", "backbone", "phase", "modules"}
    in_the_documents = {"align", "calls", "haplotag", "integration", "family", "annotation"}
    assert integrated | in_the_documents == set(STAGES) - {"intake", "review", "report"}


def test_the_callers_of_structural_variants_are_siblings_and_use_what_longcalld_found(deliver):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    dependencies = run.dependencies()
    consensus = dependencies.pop("calls__S1.A3/sv/consensus")
    callers = {f"calls__S1.A3/sv/{caller}" for caller in SV_CHILDREN[:3]}
    assert consensus == {*callers, "calls__S1.A3/longcalld", "align__S1.A3"}
    assert all(dependencies[caller] == {"align__S1.A3"} for caller in callers)
    assert [name for name in dependencies if "longcalld" in name] == ["calls__S1.A3/longcalld"]


@pytest.mark.parametrize("missing", NEEDED_FILES)
def test_a_bundle_without_a_file_that_a_caller_needs_is_refused(deliver, missing):
    """Leaving the caller out would look like a sample without its variants."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    write_site(run, write_bundle(run, [name for name in NEEDED_FILES if name != missing]))
    assert f"it has no {missing}, only " in refused_plan(run)


def upstream(dependencies, name):
    """Everything that a Task needs, directly or through other Tasks."""
    return dependencies[name].union(*(upstream(dependencies, needed) for needed in dependencies[name]))


@pytest.mark.parametrize("stage, record", [
    ("alignment_gate", GateParameters), ("longcalld", LongcalldParameters), ("calls_gate", CallGateParameters),
    ("phase", PhaseParameters)])
def test_the_values_of_a_stage_are_provisional_and_have_a_source(stage, record):
    assert set(provisional_parameters(stage)) == science_parameters(stage).keys() == {
        field.name for field in dataclasses.fields(record)} - {"provisional"}
    assert_every_value_has_a_comment(f"{stage}.provisional")


@pytest.mark.parametrize("child", SV_CHILDREN)
def test_the_values_of_a_structural_variant_caller_are_provisional_and_have_a_source(child):
    assert science_parameters("sv").keys() == set(provisional_parameters("sv")) == set(SV_CHILDREN)
    assert_every_value_has_a_comment(f"sv.provisional.{child}")


@pytest.mark.parametrize("child", CNV_CHILDREN)
def test_the_values_of_a_cnv_caller_are_provisional_and_have_a_source(child):
    assert science_parameters("cnv").keys() - set(provisional_parameters("cnv")) == {"with_spectre"}
    assert_every_value_has_a_comment(f"cnv.provisional.{child}")


@pytest.mark.parametrize("child", BACKBONE_TABLES)
def test_the_values_of_the_backbone_are_provisional_and_have_a_source(child):
    assert science_parameters("backbone").keys() == set(provisional_parameters("backbone")) == set(BACKBONE_TABLES)
    assert_every_value_has_a_comment(f"backbone.provisional.{child}")


@pytest.mark.parametrize("module", MODULES)
def test_the_values_of_a_module_are_provisional_and_have_a_source(module):
    """Whether a module runs is a decision and no value, so nothing validates it."""
    assert science_parameters("modules").keys() - set(provisional_parameters("modules")) == {f"with_{name}" for name in MODULES}
    assert_every_value_has_a_comment(f"modules.provisional.{module}")


def test_the_values_of_the_integration_are_provisional_and_have_a_source():
    """The quality of a callable place is the one of the gate, so that both files say the same about a place."""
    values = science_parameters("integration")
    assert values.keys() == set(provisional_parameters("integration")) == {field.name for field in dataclasses.fields(IntegrationParameters)} - {"min_genotype_quality"}
    assert_every_value_has_a_comment("integration.provisional")
    IntegrationParameters(20, **values)


@pytest.mark.parametrize("child", ANNOTATION_TABLES)
def test_the_values_of_the_annotation_are_provisional_and_have_a_source(child):
    """Whether a tool runs is a decision and no value, so nothing validates it."""
    values = science_parameters("annotation")
    assert values.keys() - set(provisional_parameters("annotation")) == {f"with_{tool}" for tool in TOOLS}
    assert_every_value_has_a_comment(f"annotation.provisional.{child}")
    AnnotationParameters.from_profile(values)


def test_a_tool_whose_license_is_not_clear_is_off():
    """These three wait for a decision about their licenses. The READMEs of the tools have the sentences."""
    values = science_parameters("annotation")
    assert {tool for tool in TOOLS if not values[f"with_{tool}"]} == {"annotsv", "exomiser", "svanna"}


@pytest.mark.parametrize("task, record", [("check", CheckParameters), ("compare", ComparisonParameters)])
def test_the_values_of_a_family_are_provisional_and_have_a_source(task, record):
    """The quality from which a genotype counts is the one of the gate, as for the integration."""
    values = science_parameters("family")
    assert values.keys() == set(provisional_parameters("family")) == {"check", "compare"}
    assert values[task].keys() == {field.name for field in dataclasses.fields(record)} - {"min_genotype_quality"}
    assert_every_value_has_a_comment(f"family.provisional.{task}")


def test_everything_needs_confirmation_until_the_laboratory_has_validated_it():
    """The first rule has no condition. So nobody can take a call without a mark for one that is sure."""
    first, *_ = science_parameters("integration")["confirm"]
    assert first.keys() == {"name", "reason"} and first["name"] == "not_validated"


def assert_every_value_has_a_comment(name):
    profile = files("gwflow_ont_science_profile").joinpath("science-profile.toml").read_text()
    table = profile.split(f"[{name}]\n")[1].split("\n\n")[0].rstrip("\n") + "\n"
    assert re.fullmatch(r"((#.*\n)+(\w+ = \S.*\n)+)+", table), "A value has no comment above it"


def test_each_sample_is_aligned_once_whatever_its_number_of_runs(deliver):
    files, runs = {}, []
    for number, sample_id in enumerate(["LAB-1", "LAB-1", "LAB-2"], start=1):
        run_id = synthetic.run_id(number)
        group = synthetic.read_group(run_id, sample=sample_id)
        file = {f"{number}.bam": synthetic.ubam(synthetic.make_reads(number, 2, group), group)}
        files |= file
        runs.append(sample(file, run=run_id)["runs"][0] | {"key": f"R{number}"})
    run = deliver(files, changed(ENTRY, runs=runs[:2]), changed(ENTRY, key="S2", sample_id="LAB-2", runs=runs[2:]))
    accepted(run)
    assert run.plan() == dict.fromkeys(
        ["intake__S1.R1", "intake__S1.R2", *aligned("S1"), *called("S1"), "intake__S2.R3", *aligned("S2"), *called("S2")], "run")


@pytest.mark.parametrize("before, after, reason", [
    ('"lr:hq"', '"map-ont"', "The index was built with the preset map-ont, so it cannot align with lr:hq"),
    (synthetic.MODEL, OTHER_MODEL, f"S1.R1: {synthetic.MODEL} with {synthetic.MODIFIED} is not accepted"),
    ('"deepvariant": ', '"clair3": ', f"The bundle tiny_1 names no model of deepvariant for {synthetic.MODEL} with {synthetic.MODIFIED}"),
    ('"ONT_R104"', '"ONT_R9"', "model must be one of WGS, "),
], ids=["index with another preset", "other basecall models", "no model for a caller", "an unknown model for a caller"])
def test_a_bundle_that_does_not_fit_the_run_is_not_used(deliver, before, after, reason):
    """The site profile can name another bundle than the one that the delivery was checked against."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    bundle = write_bundle(run)
    run.write(bundle, bundle.read_text().replace(before, after))
    write_site(run, bundle)
    assert reason in refused_plan(run)


@pytest.mark.parametrize("before, after, reason", [
    ("[resources.intake]", "[resources.reads]", "Provide resources for exactly intake, align, deepvariant"),
    ("[resources.align.gate]", "[resources.align.stop]", "There are resources for stop, but the children are align, read_qc"),
    ("[resources.sv.svpg]", "[resources.sv.svim]", "Provide resources for exactly sniffles2, cutesv, svpg, consensus, not sniffles2, cutesv, svim"),
    ("[resources.cnv.merge]", "[resources.cnv.join]", "There are resources for join, but the children are coverage, spectre"),
    ("[resources.calls.counts]", "[resources.calls.count]", "Provide resources for exactly deepvariant, longcalld, sv, cnv, counts, verdict, gate"),
    ("[resources.modules.mitoscope]", "[resources.modules.baldur]", "There are resources for baldur, but the children are locityper, parakit, mitoscope, homozygosity"),
    ("[resources.backbone.tiers]", "[resources.backbone.tier]", "Provide resources for exactly merge, tiers, windows, graph, resolve, verdict, not merge, tier, windows"),
    ("intake = ", "reads = ", "There is no stage named reads"),
    ("contamination = ", "verifybamid2 = ", "There are images for verifybamid2, but the children are align, read_qc"),
    ("cores = 16", "cores = 16\nqueue = \"clinical\"", "unexpected keyword argument 'queue'"),
], ids=["resources of an unknown stage", "resources of an unknown check", "unknown SV caller", "unknown CNV caller", "unknown check of the calls",
        "unknown module", "unknown child of the backbone", "image of an unknown stage", "image of an unknown check", "a queue"])
def test_a_mistake_in_the_site_profile_is_refused(deliver, before, after, reason):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    site = (run.path / "site.toml").read_text()
    assert before in site
    run.write("site.toml", site.replace(before, after))
    assert reason in refused_plan(run)


def use_release(run, manifest):
    """Name the manifest of a release in the site profile."""
    run.write("release.json", manifest)
    run.write("site.toml", (run.path / "site.toml").read_text() + '\n[release]\nmanifest = "release.json"\n')


def test_a_run_with_another_bundle_than_the_release_expects_is_refused(deliver):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    bundle = write_bundle(run)
    release = release_manifest(bundle)
    # This bundle does not fit the run in another way too, but the operator must learn first that it is the wrong one.
    run.write(bundle, bundle.read_text().replace('"release": "tiny_1"', '"release": "tiny_2"').replace(synthetic.MODEL, OTHER_MODEL))
    write_site(run, bundle)
    use_release(run, release)
    assert "The site profile names the reference bundle tiny_2, but the release expects tiny_1" in refused_plan(run)
    assert run.gwflow("run", check=False).returncode != 0


def other_file(bundle):
    bundle["files"]["fasta"]["sha256"] = "0" * 64


def missing_file(bundle):
    del bundle["files"]["dict"]


def other_models(bundle):
    bundle["basecall_models"][0]["caller_models"]["deepvariant"] = "WGS"


@pytest.mark.parametrize("change, name", [(other_file, "fasta"), (missing_file, "dict"), (other_models, "basecall models")])
def test_a_bundle_with_the_same_name_and_other_content_is_refused(deliver, change, name):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    manifest = release_manifest(write_bundle(run))
    change(manifest["reference_bundle"])
    use_release(run, manifest)
    assert f"The site profile and the release both name the reference bundle tiny_1, but these parts differ: {name}" in refused_plan(run)


@pytest.mark.parametrize("content, reason", [
    (None, "No such file or directory"), ("{", "Expecting property name"), ({"schema_version": 1}, "reference_bundle is missing"),
], ids=["no file", "no JSON", "not a release"])
def test_a_release_manifest_that_cannot_be_read_stops_the_run(deliver, content, reason):
    """Nobody can say whether the bundle is the right one."""
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    use_release(run, content or "")
    if content is None:
        (run.path / "release.json").unlink()
    assert reason in refused_plan(run)


def test_a_release_with_the_bundle_of_the_site_profile_is_planned(deliver):
    run = deliver({"reads.bam": GOOD})
    accepted(run)
    before = run.plan()
    use_release(run, release_manifest(write_bundle(run)))
    assert run.plan() == before


def refused_plan(run):
    result = run.gwflow("status", check=False)
    assert result.returncode != 0
    return result.stdout + result.stderr


def test_nothing_is_planned_after_a_refusal(deliver):
    run = deliver({"reads.bam": GOOD[:-28]})
    refused(run)
    assert run.gwflow("run", "--dry-run", check=False).returncode != 0


def test_a_manifest_that_was_not_validated_is_not_planned(deliver):
    run = deliver({"reads.bam": GOOD})
    run.write("run.json", run.path / "delivery.json")
    assert "S1.R1: not checked yet" in refused_plan(run)


def test_the_longest_accepted_keys_fit_in_the_job_names_of_nested_composites(deliver):
    entry = changed(ENTRY, key="S" * 24, runs=[changed(RUN_ENTRY, key="R" * 8)])
    run = deliver({"reads.bam": GOOD}, entry)
    accepted(run)
    run.write("workflow.py", Path(__file__).with_name("deepest_names.py"))
    plan = run.plan()
    assert set(plan.values()) == {"run"} and len(plan) == 3
    run.gwflow("run", "--dry-run")


def jobs_and_places(run):
    """The names of all jobs, and the places of all results, in the plan."""
    jobs = [job["name"] for row in run.status(details=True).values() for job in row["jobs"]]
    # A Composite Task has the name of a child here, and only the child has a place.
    places = [place for place in re.findall(r"^  \S+ <- (\S+)$", run.gwflow("run", "--dry-run").stdout, flags=re.MULTILINE) if "__" not in place]
    assert len(jobs) > 100 and len(places) > 50, (jobs, places)
    return jobs, places


def test_two_samples_of_one_batch_never_share_a_job_or_a_place(relatives):
    """The keys look as alike as they can: one begins with the other one, and both samples have a run R1."""
    run = relatives(2)
    manifest = json.loads((run.path / "run.json").read_text())
    for entry, key in zip(manifest["samples"], keys := ("S1", "S1_R1"), strict=True):
        entry["key"] = key
    with_panels(run)
    run.write("run.json", manifest)
    together = jobs_and_places(run)
    alone = []
    for key, other in zip(keys, reversed(keys)):
        change_samples(run, **{key: {"closed": False}, other: {"closed": True}})
        alone.append(jobs_and_places(run))
        assert {place.split("/")[0] for place in alone[-1][1]} == {key}
    for found, first, second in zip(together, *alone):
        assert sorted(found) == sorted([*first, *second]) and len({*found}) == len(found)


def test_every_job_name_fits_with_the_longest_keys_and_every_tool(relatives):
    """gwflow accepts names of up to 180 characters. The names of the children of a Composite Task have those of all levels above them."""
    run = relatives(3)
    manifest = json.loads((run.path / "run.json").read_text())
    keys = [letter * 24 for letter in "SMF"]
    for entry, key in zip(manifest["samples"], keys, strict=True):
        entry["key"] = key
        entry["runs"][0]["key"] = "R" * 8
    manifest["families"] = [dict(zip(("proband", "mother", "father"), keys), key="K" * 24)]
    run.write("run.json", manifest)
    with_chromosomes(run)
    released = science_parameters("modules")
    with_science_parameters(run, cnv={"with_spectre": True}, annotation={f"with_{tool}": True for tool in TOOLS},
                            modules={"with_modkit": True, "repeats": released["repeats"] | {"loci": ["HD_HTT"]}})
    names, _ = jobs_and_places(run)
    parts = [name for name in names if name.startswith("child_")]
    assert {task for task in ("spectre", "exomiser", "modkit") if any(f"_{task}__" in name for name in parts)} == {"spectre", "exomiser", "modkit"}
    assert max(map(len, names)) <= 180, max(names, key=len)


def guide_table(*header):
    """The rows of the only table with these column titles in the guide for the operator."""
    lines = [re.split(r"\s*\|\s*", line.strip("| ")) for line in GUIDE.read_text().splitlines()]
    [start] = [number for number, cells in enumerate(lines) if cells == [*header]]
    rows = lines[start + 2:]
    return rows[:rows.index([""])]


def submitted(run):
    """The numbers of Tasks and jobs that the next `gwflow run` would submit."""
    jobs, tasks = re.search(r"^Would submit (\d+) jobs across (\d+) Tasks\.$", run.gwflow("run", "--dry-run").stdout, flags=re.MULTILINE).groups()
    return int(tasks), int(jobs)


def test_the_guide_for_the_operator_has_the_numbers_of_tasks_and_jobs(relatives):
    numbers = {name: (int(tasks), int(jobs)) for name, tasks, jobs in guide_table("What", "Tasks", "Jobs")}
    one, further, family = (numbers[name] for name in ("One sample with one run", "Each further run of a sample", "The comparison of a family"))
    run = relatives(3)
    with_chromosomes(run)
    change_samples(run, S2={"closed": True}, S3={"closed": True})
    assert submitted(run) == one
    change_samples(run, S2={"closed": False}, S3={"closed": False})
    assert submitted(run) == tuple(3 * number for number in one)
    manifest = json.loads((run.path / "run.json").read_text())
    run.write("run.json", manifest | {"families": [F1]})
    assert submitted(run) == tuple(3 * number + more for number, more in zip(one, family))
    # The reads of S2 are now a second run of S1.
    first, second, _ = manifest["samples"]
    run.write("run.json", manifest | {"samples": [first | {"runs": [*first["runs"], second["runs"][0] | {"key": "R2"}]}]})
    assert submitted(run) == tuple(number + more for number, more in zip(one, further))


def test_the_guide_for_the_operator_has_the_largest_jobs(relatives):
    """Every job of one sample with at least 64 GB or 24 hours. A partition that is too small for one of them leaves it in the queue forever."""
    run = relatives(1)
    with_chromosomes(run)
    script = "import json, workflow; print(json.dumps({name: target.options for name, target in workflow.gwf.targets.items()}))"
    options = json.loads(run.command("python", "-c", script).stdout.splitlines()[-1])
    large = Counter()
    for task, row in run.status(details=True).items():
        for name in (job["name"] for job in row["jobs"] if not job["name"].endswith(("__gwflow_prepare", "__gwflow_complete"))):
            cores, memory, walltime = (options[name][request] for request in ("cores", "memory", "walltime"))
            hours = int(walltime.split(":")[0])
            if memory.endswith("g") and int(memory[:-1]) >= 64 or hours >= 24:
                large[f"`{task.replace('__S1.A3', '')}`", str(cores), f"{memory[:-1]} GB", f"{hours} h"] += 1
    documented = {(task, cores, memory, time): int(jobs) for task, jobs, cores, memory, time in guide_table("Task", "Jobs", "Cores", "Memory", "Time")}
    assert documented == large


@pytest.fixture
def image(runtime_image):
    return runtime_image("gwflow-ont-read-intake")


def ucram(image, content, *options):
    """Convert a BAM file with the real samtools."""
    return subprocess.run([*samtools_command(image), "view", "--cram", "--no-PG", *options, "-"],
                          input=content, stdout=subprocess.PIPE, check=True).stdout


def test_a_run_has_the_same_digest_as_ubam_and_as_ucram(deliver, image):
    as_ubam = accepted(deliver({"a.bam": synthetic.ubam(READS[:2], GROUP), "b.bam": synthetic.ubam(READS[2:], GROUP)}))
    for options in ([], ["--output-fmt-option", "version=3.0"], ["--output-fmt-option", "archive"]):
        files = {"reads.cram": ucram(image, synthetic.ubam(READS[::-1], GROUP), *options)}
        as_ucram = accepted(deliver(files, format="uCRAM"), "--image", image)
        assert records(as_ucram) == records(as_ubam)
    fewer = {"reads.cram": ucram(image, synthetic.ubam(READS[1:], GROUP))}
    assert records(accepted(deliver(fewer, format="uCRAM"), "--image", image)) != records(as_ubam)


def test_a_bad_ucram_is_refused_with_its_reason(deliver, image):
    good = ucram(image, GOOD)
    aligned = ucram(image, synthetic.ubam(READS, GROUP, references=CHR1, aligned=True), "--output-fmt-option", "no_ref=1")
    files = {"good.cram": good, "aligned.cram": aligned, "half.cram": good[:len(good) // 2], "end.cram": good[:-38],
             "in fact.bam": GOOD}
    problems = refused(deliver(files, format="uCRAM"), "--image", image)
    reasons = [line.removeprefix("S1.R1 ") for line in problems if " also has, " not in line]
    expected = [r"aligned\.cram is an aligned file: its header lists reference sequences\..*",
                r"half\.cram is damaged or cut off: samtools stopped with .*",
                r"end\.cram is cut off: the end-of-file marker is missing",
                r"in fact\.bam is a uBAM file, but the manifest says uCRAM"]
    assert len(reasons) == len(expected) and all(map(re.fullmatch, expected, reasons)), "\n".join(problems)


def test_ucram_files_need_the_image(deliver):
    run = deliver({"reads.cram": b"CRAM"}, format="uCRAM")
    result = validate(run)
    assert result.returncode == 2 and "Pass --image" in result.stderr


def test_ucram_declared_as_ubam_is_refused_without_the_image(deliver):
    assert refused(deliver({"reads.bam": b"CRAM\3\1"})) == ["S1.R1 reads.bam is a uCRAM file, but the manifest says uBAM"]
