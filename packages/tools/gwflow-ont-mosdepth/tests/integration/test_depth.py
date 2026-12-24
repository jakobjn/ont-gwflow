"""What the depth Task does with an unusual alignment or an unusual set of windows."""

import json
from pathlib import Path

import pytest
from in_image import alignment

EXAMPLE = Path(__file__).resolve().parents[2] / "example"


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
