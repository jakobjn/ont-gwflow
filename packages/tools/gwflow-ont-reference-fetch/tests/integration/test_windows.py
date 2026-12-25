"""Build depth windows from small region files. The expected windows are worked out by hand."""

import gzip
import json

import pytest

WORKFLOW = """
import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_reference_fetch import DepthRegions, WindowParameters, depth_windows

gwf = Workflow(defaults={"cores": 1, "memory": "500m", "walltime": "00:10:00"})
for key, case in json.loads(Path(__file__).with_name("cases.json").read_text()).items():
    gwf.task(depth_windows(regions=DepthRegions({name: name for name in case["included"]}, {name: name for name in case["excluded"]}, "genome.fa.fai"),
                           parameters=WindowParameters(window_size=10, min_window_size=5), image=os.environ["WORKFLOW_SIF"]),
             alias="windows", key=key, result_dir=key)
"""
FAI = "chr1\t100\t6\t60\t61\nchrX\t40\t114\t60\t61\n"
CHR1 = "chr1\t0\t20\nchr1\t15\t50\textra column\n#chr1\t70\t90\nchr1\t60\t64\n"  # Two regions overlap, and the last one is too short.
CHRX = "chrX\t10\t40\n"
GAPS = "chr1\t12\t14\nchrX\t0\t12\nchr2\t0\t99\n"
REPEATS = "chr1\t30\t33\nchr1\t14\t16\n"  # Not sorted, and next to a gap
WINDOWS = {"chr1": [(0, 6), (6, 12), (16, 23), (23, 30), (33, 41), (41, 50)], "chrX": [(12, 21), (21, 30), (30, 40)]}


@pytest.fixture
def build(run_directory, runtime_image, tmp_path):
    """Run one Task for each case, which names its included and excluded files."""
    entry = tmp_path / "workflow.py"
    entry.write_text(WORKFLOW)

    def build(files, **cases):
        cases = {key: {"included": included, "excluded": excluded} for key, (included, excluded) in cases.items()}
        run = run_directory(entry, files={"genome.fa.fai": FAI, "cases.json": cases} | files,
                            env={"WORKFLOW_SIF": runtime_image("gwflow-ont-reference-fetch")})
        run.run()
        return run
    return build


def test_windows_fill_what_the_excluded_regions_leave(build):
    run = build({"chr1.bed.gz": gzip.compress(CHR1.encode()), "chrX.bed": CHRX, "gaps.bed": GAPS, "repeats.bed.gz": gzip.compress(REPEATS.encode())},
                all=(["chr1.bed.gz", "chrX.bed"], ["gaps.bed", "repeats.bed.gz"]))
    run.wait()
    lines = [line.split("\t") for line in (run.results / "all/depth_regions.bed").read_text().splitlines()]
    assert [(name, int(start), int(end)) for name, start, end in lines] == [(name, *window) for name, windows in WINDOWS.items() for window in windows]
    # An operator can compare the numbers with those in the documentation.
    assert json.loads((run.results / "all/summary.json").read_text()) == {"chr1": {"windows": 6, "bases": 43}, "chrX": {"windows": 3, "bases": 28}}


def test_files_that_do_not_fit_are_refused(build):
    files = {"chrX.bed": CHRX, "ensembl.bed": "X\t10\t40\n", "other.bed": "chr1\t0\t101\n", "all.bed": "chrX\t0\t36\n", "text.bed": "chrX 10 40\n",
             "gaps.bed": "X\t0\t12\n"}
    run = build(files, name=(["chrX.bed", "ensembl.bed"], []), length=(["other.bed"], []), nothing=(["chrX.bed"], ["all.bed"]), format=(["text.bed"], []), gaps=(["chrX.bed"], ["gaps.bed"]))
    for key, problem in {"name": "X is not in the reference", "length": "a region ends at chr1:101, after the end of chr1 at 100",
                         "nothing": "no window is left on chrX", "format": "text.bed: line 1 is not that of a BED file",
                         "gaps": "gaps.bed has no region on chrX, so it leaves nothing out"}.items():
        with pytest.raises(AssertionError, match=problem):
            run.wait(f"windows__{key}")
        assert not (run.results / key).exists()
