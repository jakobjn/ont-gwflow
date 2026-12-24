"""What the real VerifyBamID2 says about invented people, and what it says to others."""

import json
import socket
import threading
from pathlib import Path

import pytest
from in_image import alignment, in_image
from synthetic_sample import Genome, Person, aligned, mixed

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
GENOME = Genome.invent(1)
READS, FOREIGN = (Person(GENOME, name).reads(depth=15) for name in "ab")
REFERENCE = {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai()} | {
    f"panel.{suffix}": text for suffix, text in GENOME.panel().items()}


@pytest.fixture
def estimate(run_directory, runtime_image, tmp_path):
    """Run the Task on some reads. Return the metrics by name, and the finished run directory."""
    def estimate(reads, **files):
        bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, aligned(reads), GENOME.lengths)
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-verifybamid2")},
                            files=REFERENCE | {"alignment.bam": bam, "alignment.bam.bai": bai} | files)
        run.run()
        run.wait()
        metrics = json.loads((run.results / "S1/A3/contamination/metrics.json").read_text())["metrics"]
        return {entry["metric"]: (entry["value"], entry["reason"]) for entry in metrics}, run
    return estimate


@pytest.mark.parametrize("fraction", [0, 0.03, 0.1])
def test_the_estimate_is_near_the_true_fraction(estimate, fraction):
    metrics, _ = estimate(mixed(READS, FOREIGN, fraction))
    assert metrics["contamination"][0] == pytest.approx(fraction, rel=0.25, abs=0.002)
    assert metrics["contamination_markers"][0] > 1000


@pytest.mark.parametrize("reads", [[], READS[:len(READS) // 2]], ids=["no reads", "half of the chromosomes"])
def test_too_few_markers_give_a_reason_and_not_an_estimate(estimate, reads):
    metrics, _ = estimate(reads)
    assert metrics == {"contamination": (None, "VerifyBamID2 needs more than 1000 covered markers and more than 10% of the panel.")}


def test_another_failure_is_not_taken_for_too_few_markers(estimate):
    with pytest.raises(AssertionError, match="VerifyBamID2 failed. Its messages can hold findings, so they are in verifybamid2.log"):
        estimate(READS, **{"panel.UD": "0.1\n" * len(GENOME.variants)})


def test_other_users_cannot_read_the_ancestry_of_a_sample(estimate):
    """VerifyBamID2 prints its principal components."""
    _, run = estimate(READS)
    holding = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink()
               and (path.suffix == ".Ancestry" or b"Intended Sample" in path.read_bytes())]
    assert {path.name for path in holding} == {"estimate.Ancestry", "verifybamid2.log"}
    assert not any(path.stat().st_mode & 0o007 for path in holding)


def test_the_tool_sends_its_report_to_the_proxy(runtime_image, tmp_path):
    """The Task relies on this to keep the report on the machine. The tool sends one after half of its runs, chosen at random."""
    alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, aligned(READS), GENOME.lengths)
    for name, text in REFERENCE.items():
        (tmp_path / name).write_text(text)
    requests = []
    with socket.create_server(("127.0.0.1", 0)) as server:
        def answer():
            while not requests:
                connection, _ = server.accept()
                with connection:
                    requests.append(connection.recv(4096))
                    connection.sendall(b"HTTP/1.0 200 OK\r\n\r\n")

        threading.Thread(target=answer, daemon=True).start()
        for _ in range(30):
            in_image(runtime_image("gwflow-ont-verifybamid2"), tmp_path,
                     f"export http_proxy=http://127.0.0.1:{server.getsockname()[1]}\n"
                     "verifybamid2 --SVDPrefix panel --Reference genome.fa --BamFile a.bam --Output estimate --ReadType long 2>&1")
            if requests:
                break
    assert requests and requests[0].startswith(b"GET http://csgph.sph.umich.edu/ph/?pgm=VerifyBamID2")
