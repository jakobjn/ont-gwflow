"""What the Task does with an alignment that is empty or damaged, and with other references."""

import gzip
from pathlib import Path

import pytest
import synthetic_svs as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
BAM = EXAMPLE / "alignment.bam"
RESULTS = "sv.vcf.gz", "sv.vcf.gz.tbi", "sv.snf"


@pytest.fixture
def call(run_directory, runtime_image):
    """Run the example with other files. The run directory comes back, whether the job succeeded or not."""
    def call(files=None):
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-sniffles2")}, files=files or {})
        run.run()
        return run
    return call


def lines(run):
    return gzip.decompress((run.results / "S1/A3/sniffles2/sv.vcf.gz").read_bytes()).decode().splitlines()


@pytest.mark.parametrize("reads", [[], [("read", "ACGT" * 500)], list(synthetic.reads(person=synthetic.REFERENCE))],
                         ids=["no reads", "no aligned reads", "no variants"])
def test_an_alignment_without_variants_gives_an_empty_callset(call, runtime_image, tmp_path, reads):
    files = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, reads)
    run = call(files)
    run.wait()
    assert lines(run)[-1].split("\t")[8:] == ["FORMAT", "S1"]
    for name in RESULTS:
        assert (run.results / "S1/A3/sniffles2" / name).stat().st_size


@pytest.mark.parametrize("kind, expected", [
    ("turned around", [("chr1", 26000, "A]chr2:7000]"), ("chr1", 26001, "[chr2:7002[A"), ("chr2", 7000, "G]chr1:26000]"), ("chr2", 7001, "[chr1:26002[C")]),
    ("same direction", []),
])
def test_translocations(call, runtime_image, tmp_path, kind, expected):
    """Sniffles2 2.8.1 has two known faults: it loses one kind (its issue 612), and two mates are one base too high (issue 617).

    If a new version fails here because it has the fixes, correct the README, and CAN_CALL in the consensus. All four junctions should be here then.
    """
    run = call(synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, synthetic.reads(person=synthetic.TRANSLOCATED[kind])))
    run.wait()
    records = [line.split("\t") for line in lines(run) if not line.startswith("#")]
    assert [(record[0], int(record[1]), record[4]) for record in records] == expected


@pytest.mark.parametrize("content", [BAM.read_bytes()[:-28], synthetic.damaged(BAM)], ids=["without its end", "with a damaged block"])
def test_a_damaged_alignment_fails_the_job_without_its_messages(call, content):
    """With a damaged block, Sniffles2 itself reports success, and leaves out a chromosome."""
    run = call({"alignment.bam": content})
    with pytest.raises(AssertionError, match="Sniffles2 failed, or could not read the whole alignment") as failure:
        run.wait()
    assert "[E::" not in str(failure.value) and "Traceback" not in str(failure.value)
    assert not (run.results / "S1/A3/sniffles2").exists()


def test_the_callset_is_the_same_in_every_run(call):
    first, second = call(), call()
    for run in (first, second):
        run.wait()
    assert lines(first) == lines(second) and len(lines(first)) > 11


@pytest.mark.parametrize("files, reason", [
    ({"genome.fa.fai": (EXAMPLE / "genome.fa.fai").read_text().replace("chr", "")}, "The reference has none of chr1 to chr22, chrX, and chrY"),
    ({"repeats.bed": "1\t7400\t7600\n"}, "Sniffles2 failed"),
], ids=["reference", "tandem repeats"])
def test_files_with_other_chromosome_names_are_refused(call, files, reason):
    run = call(files)
    with pytest.raises(AssertionError, match=reason):
        run.wait()


def test_the_messages_go_to_a_closed_file(call):
    run = call()
    run.wait()
    log, = run.path.glob("work/**/sniffles2.log")
    assert "Wrote 11 called SVs" in log.read_text() and not log.stat().st_mode & 0o007
    assert not any(b"SVs" in path.read_bytes() for path in run.path.glob(".gwf/logs/**/*.std*"))
