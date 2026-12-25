"""What the Task does with an alignment that is empty or damaged, and with other references."""

import gzip
from pathlib import Path

import pytest
import synthetic_svs as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
BAM = EXAMPLE / "alignment.bam"
INVERSIONS = "/opt/conda/envs/runtime/lib/python3.12/site-packages/cuteSV/cuteSV_resolveINV.py"  # In the image


@pytest.fixture
def call(run_directory, runtime_image):
    """Run the example with other files. The run directory comes back, whether the job succeeded or not."""
    def call(files=None, **env):
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cutesv"), **env}, files=files or {})
        run.run()
        return run
    return call


def lines(run):
    return gzip.decompress((run.results / "S1/A3/cutesv/sv.vcf.gz").read_bytes()).decode().splitlines()


@pytest.mark.parametrize("reads", [[], [("read", "ACGT" * 500)], list(synthetic.reads(person=synthetic.REFERENCE))],
                         ids=["no reads", "no aligned reads", "no variants"])
def test_an_alignment_without_variants_gives_an_empty_callset(call, runtime_image, tmp_path, reads):
    files = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, reads)
    run = call(files)
    run.wait()
    assert lines(run)[-1].split("\t")[8:] == ["FORMAT", "S1"]
    assert gzip.decompress((run.results / "S1/A3/cutesv/sv.vcf.gz.tbi").read_bytes()).startswith(b"TBI\1")


@pytest.mark.parametrize("kind, expected", [
    ("turned around", [("chr1", 26000, "A]chr2:6999]"), ("chr1", 26001, "[chr2:7001[A")]),
    ("same direction", [("chr1", 26000, "A[chr2:7001["), ("chr1", 26001, "]chr2:7000]A")]),
])
def test_both_kinds_of_translocation_are_called(call, runtime_image, tmp_path, kind, expected):
    """Nobody else calls the one that keeps the direction, so the pipeline depends on cuteSV for it."""
    run = call(synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, synthetic.reads(person=synthetic.TRANSLOCATED[kind])))
    run.wait()
    records = [line.split("\t") for line in lines(run) if not line.startswith("#")]
    assert [(record[0], int(record[1]), record[4]) for record in records] == expected


@pytest.mark.parametrize("content", [BAM.read_bytes()[:-28], synthetic.damaged(BAM)], ids=["without its end", "with a damaged block"])
def test_a_damaged_alignment_fails_the_job_without_its_messages(call, content):
    run = call({"alignment.bam": content})
    with pytest.raises(AssertionError, match="cuteSV failed, or could not read the whole alignment") as failure:
        run.wait()
    assert "[E::" not in str(failure.value) and "Traceback" not in str(failure.value)
    assert not (run.results / "S1/A3/cutesv").exists()


def test_the_job_fails_if_cutesv_leaves_out_the_calls_of_one_type(call, tmp_path):
    """cuteSV itself reports success then."""
    broken = tmp_path / "broken.py"
    broken.write_text("def run_inv(*args):\n    raise RuntimeError('broken for this test')\n")
    run = call(APPTAINER_BIND=f"{broken}:{INVERSIONS}:ro")
    with pytest.raises(AssertionError, match="cuteSV failed"):
        run.wait()
    log, = run.path.glob("work/**/cutesv.log")
    assert "LocalError" in log.read_text() and "Finished in" in log.read_text()


def test_the_callset_is_the_same_in_every_run(call):
    first, second = call(), call()
    for run in (first, second):
        run.wait()
    assert lines(first) == lines(second) and len(lines(first)) > 10


def test_a_reference_with_other_chromosome_names_is_refused(call):
    run = call({"genome.fa.fai": (EXAMPLE / "genome.fa.fai").read_text().replace("chr", "")})
    with pytest.raises(AssertionError, match="The reference has none of chr1 to chr22, chrX, and chrY"):
        run.wait()


def test_the_messages_go_to_a_closed_file(call):
    run = call()
    run.wait()
    log, = run.path.glob("work/**/cutesv.log")
    assert "Finished chr1:INV" in log.read_text() and not log.stat().st_mode & 0o007
    assert not any(b"chr1:INV" in path.read_bytes() for path in run.path.glob(".gwf/logs/**/*.std*"))
