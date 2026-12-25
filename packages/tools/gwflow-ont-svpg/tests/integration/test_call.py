"""What the Task does with an alignment that is empty or damaged, with other graphs, and with a failing minigraph."""

import gzip
from pathlib import Path

import pytest
import synthetic_svs as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
BAM = EXAMPLE / "alignment.bam"
MINIGRAPH = "/opt/conda/envs/runtime/bin/minigraph"  # In the image
GRAPH = synthetic.graph()


@pytest.fixture
def call(run_directory, runtime_image):
    """Run the example with other files. The run directory comes back, whether the job succeeded or not."""
    def call(files=None, **env):
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-svpg"), **env}, files=files or {})
        run.run()
        return run
    return call


def lines(run):
    return gzip.decompress((run.results / "S1/A3/svpg/sv.vcf.gz").read_bytes()).decode().splitlines()


@pytest.mark.parametrize("reads", [[], [("read", "ACGT" * 500)], list(synthetic.reads(person=synthetic.REFERENCE))],
                         ids=["no reads", "no aligned reads", "no variants"])
def test_an_alignment_without_variants_gives_an_empty_callset(call, runtime_image, tmp_path, reads):
    files = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, reads)
    run = call(files)
    run.wait()
    assert lines(run)[-1].split("\t")[8:] == ["FORMAT", "S1"]
    assert gzip.decompress((run.results / "S1/A3/svpg/sv.vcf.gz.tbi").read_bytes()).startswith(b"TBI\1")


@pytest.mark.parametrize("content", [BAM.read_bytes()[:-28], synthetic.damaged(BAM)], ids=["without its end", "with a damaged block"])
def test_a_damaged_alignment_fails_the_job_without_its_messages(call, content):
    run = call({"alignment.bam": content})
    with pytest.raises(AssertionError, match="SVPG failed, or could not read the whole alignment") as failure:
        run.wait()
    assert "[E::" not in str(failure.value) and "Traceback" not in str(failure.value)
    assert not (run.results / "S1/A3/svpg").exists()


def test_the_job_fails_if_minigraph_fails(call, tmp_path):
    """SVPG itself does not notice that, and leaves out variants."""
    broken = tmp_path / "minigraph"
    broken.write_text("#!/bin/sh\nexit 1\n")
    broken.chmod(0o755)
    run = call(APPTAINER_BIND=f"{broken}:{MINIGRAPH}:ro")
    with pytest.raises(AssertionError, match="SVPG failed"):
        run.wait()


@pytest.mark.parametrize("graph, reason", [
    (GRAPH.replace("#chrX\t", "#chrW\t"), "chrX has 12000 bases in the reference, and 0 in the graph"),
    (GRAPH.replace(synthetic.GENOME["chr2"], synthetic.GENOME["chr2"][:-10]).replace("LN:i:14000", "LN:i:13990"),
     "chr2 has 14000 bases in the reference, and 13990 in the graph"),
], ids=["without a chromosome", "of another reference"])
def test_a_graph_of_another_reference_is_refused(call, graph, reason):
    run = call({"graph.gfa.gz": gzip.compress(graph.encode())})
    with pytest.raises(AssertionError, match=reason):
        run.wait()


def test_a_reference_with_other_chromosome_names_is_refused(call):
    run = call({"genome.fa.fai": (EXAMPLE / "genome.fa.fai").read_text().replace("chr", "")})
    with pytest.raises(AssertionError, match="The reference has none of chr1 to chr22, chrX, and chrY"):
        run.wait()


def test_the_callset_is_the_same_in_every_run(call, runtime_image, tmp_path):
    """SVPG takes 100 random reads of a variant with more. The second run also has a graph that is not compressed."""
    insertion = [("chr1", 5000, 7500), synthetic.INSERTED["chr1"], ("chr1", 7500, 10000)]
    files = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, synthetic.reads(person=[insertion], depth=200, rate=0.05))
    first, second = call(files), call(files | {"graph.gfa.gz": GRAPH})
    for run in (first, second):
        run.wait()
    assert lines(first) == lines(second)
    call, = (line.split("\t") for line in lines(first) if not line.startswith("#"))
    assert call[0] == "chr1" and abs(int(call[1]) - 7500) < 10 and ";SUPPORT=100;" in call[7]


def test_the_messages_go_to_a_closed_file(call):
    run = call()
    run.wait()
    log, = run.path.glob("work/**/svpg.log")
    assert "Final insertion candidates: 3" in log.read_text() and not log.stat().st_mode & 0o007
    assert not any(b"candidates" in path.read_bytes() for path in run.path.glob(".gwf/logs/**/*.std*"))
