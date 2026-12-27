"""What the QDNAseq Task does with an alignment that has nothing to call, and with a damaged one."""

import gzip
import json
from pathlib import Path

import pytest
from gwflow_ont_samples import DEPTH_CALLS_SCHEMA, schema_problems
from in_image import alignment, in_image
from synthetic_depth import DAMAGE, reads

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
EMPTY_BINS = "At least half of the bins have no reads, so there is no normal depth to compare with."
CHROMOSOMES = {"chr20": 1_000_000, "chr21": 1_000_000, "chr22": 1_000_000, "chrX": 500_000}


# The bins of the example with places that QDNAseq leaves out: no sequence, on the blacklist, and unusual in the reference samples.
BINS_WITH_FILTERS = """
suppressPackageStartupMessages(library(QDNAseq))
bins <- get(load("example.rda"))
data <- Biobase::pData(bins)
data$gc[data$chromosome == "20" & data$start < 50000] <- NA
data$blacklist[data$chromosome == "20" & data$start > 300000 & data$end <= 350000] <- 12.5
data$residual[data$chromosome == "21" & data$start > 950000] <- NA
Biobase::pData(bins) <- data
save(bins, file = "bins.rda")
"""


@pytest.fixture
def qdnaseq(run_directory, runtime_image, tmp_path):
    """The run directory of the example with other reads, after the job was submitted."""
    def qdnaseq(depth, damage=None, files={}):
        records = reads({name: [(0, length, depth)] for name, length in CHROMOSOMES.items()})
        bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, records, list(CHROMOSOMES.items()))
        if damage:
            bam.write_bytes(damage(bam.read_bytes()))
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-qdnaseq")}, files={"alignment.bam": bam, "alignment.bam.bai": bai} | files)
        run.run()
        return run
    return qdnaseq


@pytest.mark.parametrize("depth, reason, bins", [
    (4, None, 600), (0.5, None, 600), (0.1, EMPTY_BINS, 0), (0, EMPTY_BINS, 0),
], ids=["no variant", "a low depth", "mostly empty bins", "no reads"])
def test_nothing_to_call_gives_an_empty_document(qdnaseq, depth, reason, bins):
    run = qdnaseq(depth)
    run.wait()
    document = json.loads((run.results / "S1/A3/qdnaseq/calls.json").read_text())
    assert schema_problems(document, DEPTH_CALLS_SCHEMA) == []
    assert document["calls"] == [] and [region["reason"] for region in document["regions"]] == [reason] * 3
    header, *lines = gzip.decompress((run.results / "S1/A3/qdnaseq/bins.tsv.gz").read_bytes()).decode().splitlines()
    assert header.split("\t") == ["chromosome", "start", "end", "reads", "copies", "segment"] and len(lines) == bins


def test_a_place_that_qdnaseq_leaves_out_does_not_look_normal(qdnaseq, runtime_image, tmp_path):
    (tmp_path / "example.rda").write_bytes((EXAMPLE / "bins.rda").read_bytes())
    in_image(runtime_image("gwflow-ont-qdnaseq"), tmp_path, "Rscript --vanilla -", input=BINS_WITH_FILTERS)
    run = qdnaseq(4, files={"bins.rda": tmp_path / "bins.rda"})
    run.wait()
    document = json.loads((run.results / "S1/A3/qdnaseq/calls.json").read_text())
    assert schema_problems(document, DEPTH_CALLS_SCHEMA) == [] and document["calls"] == []
    assert [(region["chromosome"], region["start"], region["end"], region["reason"] is None) for region in document["regions"]] == [
        ("chr20", 0, 50_000, False), ("chr20", 50_000, 300_000, True), ("chr20", 300_000, 350_000, False), ("chr20", 350_000, 1_000_000, True),
        ("chr21", 0, 950_000, True), ("chr21", 950_000, 1_000_000, False), ("chr22", 0, 1_000_000, True)]
    reason, = {region["reason"] for region in document["regions"]} - {None}
    assert reason.startswith("QDNAseq leaves out the bins here")


@pytest.mark.parametrize("damage", DAMAGE.values(), ids=DAMAGE)
def test_a_damaged_alignment_fails(qdnaseq, damage):
    """QDNAseq itself reports success, and counts the reads before the damage."""
    run = qdnaseq(4, damage)
    with pytest.raises(AssertionError, match="QDNAseq failed, or could not read the whole alignment. Its messages can hold findings, so they are in qdnaseq.log"):
        run.wait()
    assert not (run.results / "S1/A3/qdnaseq").exists()


def test_other_users_cannot_read_what_qdnaseq_prints(qdnaseq):
    run = qdnaseq(4)
    run.wait()
    holding = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink() and b"Performing segmentation" in path.read_bytes()]
    assert [path.name for path in holding] == ["qdnaseq.log"]
    assert not holding[0].stat().st_mode & 0o007
