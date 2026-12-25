"""What the depth Task does with an unusual alignment or an unusual set of windows."""

import gzip
import json
import os
from pathlib import Path

import pytest
from in_image import alignment

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
# The example with bins of 400 bases instead of the windows of a file
BINS = (EXAMPLE / "workflow.py").read_text().replace('windows="windows.bed"', "bin_size=400").replace("mosdepth_windows", "mosdepth_bins")


@pytest.fixture
def depth(run_directory, runtime_image, tmp_path):
    def depth(records, windows):
        bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, records, [("chr1", 1000), ("chrX", 500)])
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-mosdepth")},
                            files={"alignment.bam": bam, "alignment.bam.bai": bai, "windows.bed": windows})
        run.run()
        run.wait()
        return run.results / "S1/A3/depth"
    return depth


def test_an_alignment_without_reads_has_a_depth_of_zero(depth):
    results = depth([], "chr1\t0\t100\nchrX\t0\t100\n")
    assert json.loads((results / "metrics.json").read_text())["metrics"][0]["value"] == 0


def test_windows_without_an_autosome_are_a_mistake_and_not_a_depth_of_zero(depth):
    with pytest.raises(AssertionError, match="windows.bed has no window on chr1 to chr22"):
        depth([], "chrX\t0\t100\n")


def test_equal_bins_cover_every_chromosome(run_directory, runtime_image, tmp_path):
    read = ("read", 0, "chr1", 301, 60, "200M", "*", 0, 0, "*", "*")
    bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, [read], [("chr1", 1000), ("chrX", 500)])
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-mosdepth")},
                        files={"alignment.bam": bam, "alignment.bam.bai": bai, "workflow.py": BINS})
    run.run()
    run.wait()
    results = run.results / "S1/A3/depth"
    lines = gzip.decompress((results / "depth.regions.bed.gz").read_bytes()).decode().splitlines()
    assert lines == ["chr1\t0\t400\t0.25", "chr1\t400\t800\t0.25", "chr1\t800\t1000\t0.00", "chrX\t0\t400\t0.00", "chrX\t400\t500\t0.00"]
    # The summary leaves out a chromosome without reads.
    summary = dict(line.split("\t")[::3] for line in (results / "depth.mosdepth.summary.txt").read_text().splitlines())
    assert summary["chr1"] == "0.20" and "chrX" not in summary, summary


@pytest.mark.parametrize("workflow", [(EXAMPLE / "workflow.py").read_text(), BINS], ids=["windows", "bins"])
def test_a_damaged_alignment_is_not_a_low_depth(run_directory, runtime_image, tmp_path, workflow):
    records = [(f"read{number}", 0, "chr1", 1 + number % 800, 60, "200M", "*", 0, 0, "*", "*") for number in range(20000)]
    bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, records, [("chr1", 1000), ("chrX", 500)])
    os.truncate(bam, bam.stat().st_size // 2)
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-mosdepth")},
                        files={"alignment.bam": bam, "alignment.bam.bai": bai, "windows.bed": "chr1\t0\t1000\n", "workflow.py": workflow})
    run.run()
    with pytest.raises(AssertionError, match="exited with"):
        run.wait()
    assert not (run.results / "S1/A3/depth").exists()
