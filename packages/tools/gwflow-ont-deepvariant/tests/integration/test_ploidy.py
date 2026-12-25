"""What the calling Task does with other karyotypes and other alignments. A program of tests/stand_in stands in for DeepVariant."""

import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest
from in_image import alignment

PACKAGE = Path(__file__).resolve().parents[2]
EXAMPLE, ENTRY = PACKAGE / "example", Path(__file__).with_name("samples.py")
# An autosome says nothing about the ploidy of chrX and chrY.
UNCLEAR_AUTOSOME = json.loads((EXAMPLE / "karyotype.json").read_text()) | {"karyotype": "not_confident", "reason": "A part of chr9 differs from the rest."}
CONTIGS = {"chr1": 4000, "chr2": 2000, "chrX": 4000, "chrY": 3000}
# The genotype and filter of the sites in the example. Of the 30 reads, 6 differ at chrX:1700, 24 at chrX:2500, and 15 at chrX:3500.
# DeepVariant itself gave the same.
DIPLOID = {("chr1", 1500): ("0/1", "PASS"), ("chr1", 2500): ("1/1", "PASS"), ("chrX", 500): ("0/1", "PASS"), ("chrX", 1700): ("./.", "NoCall"),
           ("chrX", 2500): ("0/1", "PASS"), ("chrX", 3500): ("0/1", "PASS"), ("chrY", 2000): ("1/1", "PASS")}
HAPLOID = DIPLOID | {("chrX", 1700): ("0/0", "RefCall"), ("chrX", 2500): ("1/1", "PASS"), ("chrX", 3500): ("./.", "NoCall")}


@pytest.fixture
def register(run_directory, stand_in):
    """A run directory with samples, each given by its sex chromosomes, and if needed by its alignment and number of shards."""
    def register(samples, files=None, **env):
        image, needed = stand_in("gwflow-ont-deepvariant")
        names = ("genome.fa", "genome.fa.fai", "par.bed", "alignment.bam", "alignment.bam.bai")
        files = {name: EXAMPLE / name for name in names} | (files or {}) | {
            f"karyotypes/{key}.json": UNCLEAR_AUTOSOME | {"sex_chromosomes": sex} for key, (sex, *_) in samples.items()}
        files["samples.json"] = {key: {"bam": "alignment.bam", "shards": 3} | dict(*options) for key, (_, *options) in samples.items()}
        return run_directory(ENTRY, files=files, env={"WORKFLOW_SIF": image} | needed | env, cores=4)
    return register


def records(path):
    """The name of the sample, and the records as lists of fields."""
    lines = [line.split("\t") for line in gzip.decompress(path.read_bytes()).decode().splitlines() if not line.startswith("##")]
    return lines[0][-1], lines[1:]


def genotypes(path):
    """The genotype and the filter of every site where reads differ from the reference."""
    return {(contig, int(position)): (values.split(":")[0], call_filter)
            for contig, position, _, _, alternate, _, call_filter, _, _, values in records(path)[1] if alternate != "<*>"}


def covered(path):
    """The number of bases of each contig that the records of a gVCF file cover."""
    bases = {}
    for contig, position, _, _, _, _, _, info, *_ in records(path)[1]:
        end = int(info.removeprefix("END=")) if info.startswith("END=") else int(position)
        bases[contig] = bases.get(contig, 0) + end - int(position) + 1
    return bases


def test_only_a_confident_xy_is_called_as_haploid(register):
    samples = {"S1": ["XY"], "S2": ["XX"], "S3": ["not_confident"], "S4": ["XXY"], "S5": ["X"], "S6": ["XYY"]}
    run = register(samples)
    planned = run.plan()
    assert planned == {f"deepvariant__{key}": "run" for key in samples}
    jobs = {key: {job["name"].split("__")[-1] for job in run.status(f"deepvariant__{key}", details=True)[f"deepvariant__{key}"]["jobs"]}
            for key in samples}
    assert set(map(frozenset, jobs.values())) == {frozenset(jobs["S1"])}
    run.run()
    run.wait(timeout=300)
    for key in samples:
        for name in ("calls.vcf.gz", "calls.g.vcf.gz"):
            assert genotypes(run.results / key / name) == (HAPLOID if key == "S1" else DIPLOID), (key, name)
            assert records(run.results / key / name)[0] == key
        assert covered(run.results / key / "calls.g.vcf.gz") == CONTIGS

    # Other users can read the job logs. DeepVariant shows its options, so they would tell who has one chrX and one chrY.
    logs = [path for path in (run.path / ".gwf/logs").rglob("*") if path.is_file()]
    assert any(path.stat().st_mode & 0o004 for path in logs) and not [path for path in logs if b"haploid" in path.read_bytes()]
    messages = [path for path in run.path.rglob("deepvariant.log") if b"--haploid_contigs" in path.read_bytes()]
    assert messages and not any(path.stat().st_mode & 0o007 for path in messages)


def test_contigs_without_reads(register, runtime_image, tmp_path):
    lengths = list(CONTIGS.items()) + [("chrM", 600)]
    empty = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, [], lengths)
    run = register({"S1": ["XY", {"bam": "empty.bam"}]}, dict(zip(("empty.bam", "empty.bam.bai"), empty, strict=True)))
    run.run()
    run.wait()
    assert records(run.results / "S1/calls.vcf.gz") == ("S1", [])
    assert covered(run.results / "S1/calls.g.vcf.gz") == CONTIGS


def test_an_alignment_that_is_cut_off_is_not_called(register):
    """DeepVariant itself succeeds without the end marker, although reads can be missing."""
    run = register({"S1": ["XY", {"bam": "cut.bam"}]},
                   {"cut.bam": (EXAMPLE / "alignment.bam").read_bytes()[:-28], "cut.bam.bai": EXAMPLE / "alignment.bam.bai"})
    run.run()
    with pytest.raises(AssertionError, match="alignment.bam is damaged or cut off"):
        run.wait()


def test_the_shards_and_their_order_do_not_change_the_result(register):
    # The first shard ends last.
    run = register({"S1": ["XY", {"shards": 1}], "S2": ["XY", {"shards": 4}]}, APPTAINERENV_STAND_IN_FAULT="late")
    run.run()
    run.wait()
    for name in ("calls.vcf.gz", "calls.g.vcf.gz"):
        assert records(run.results / "S1" / name)[1] == records(run.results / "S2" / name)[1]
        assert (run.results / "S2" / f"{name}.tbi").stat().st_size


@pytest.mark.parametrize(("fault", "reason"), [
    ("lost", "calls.g.vcf.gz does not have each contig once, in the order of the reference"),
    ("renamed", "The shards have different headers"),
])
def test_an_incomplete_shard_stops_the_gather(register, fault, reason):
    run = register({"S1": ["XY"]}, APPTAINERENV_STAND_IN_FAULT=fault)
    run.run()
    with pytest.raises(AssertionError, match=reason):
        run.wait()


def test_a_wrong_input_stops_the_calling(register):
    run = register({"S1": ["XX"], "S2": ["XY"]}, {"par.bed": "X\t0\t1000\nY\t0\t1000\n"})
    run.write("karyotypes/S2.json", UNCLEAR_AUTOSOME | {"schema_version": 2})
    run.run()
    with pytest.raises(AssertionError, match="par.bed has no region on chrX"):
        run.wait("deepvariant__S1")
    run.write("par.bed", EXAMPLE / "par.bed")
    run.run("deepvariant__S2")
    with pytest.raises(AssertionError, match="karyotype.json has a schema version that this Task does not know"):
        run.wait("deepvariant__S2")


@pytest.mark.parametrize(("options", "reason"), [
    (["--gpu"], "unrecognized arguments: --gpu"),
    (["--phase_vcf", "false"], "--phase_vcf takes its value after an equals sign"),
    (["--model_type", "ONT"], "invalid choice: 'ONT'"),
    ([], "--output_vcf is required"),
])
def test_the_stand_in_refuses_what_deepvariant_refuses(options, reason):
    command = [sys.executable, PACKAGE / "tests/stand_in/run_deepvariant", "--ref=genome.fa", "--reads=alignment.bam",
               *([] if "--model_type" in options else ["--model_type=ONT_R104"]), *options]
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode and reason in result.stderr
