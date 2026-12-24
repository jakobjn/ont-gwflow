"""How the metrics of runs are combined. The command of the Task runs here with a stand-in for samtools."""

import json
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_read_qc import Resources, RunMetrics, read_qc
from gwflow_ont_samples import QC_METRICS_SCHEMA, AlignedSample, schema_problems

LAUNCH = "micromamba run -p /opt/conda/envs/runtime "


def build(runs=("R1", "R2"), **options):
    return read_qc(metrics=RunMetrics({run: f"/intake/{run}/metrics.json" for run in runs}),
                   alignment=AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai"),
                   **({"image": "/local/example.sif"} | options))


def run_metrics(reads):
    """The part of the read metrics that is used here, for reads with a length in whole hundreds and a quality."""
    def steps(column):
        return [{"from": value, "reads": len(chosen), "bases": sum(length for length, _ in chosen)}
                for value in sorted({read[column] for read in reads}) if (chosen := [r for r in reads if r[column] == value])]

    return {"schema_version": 1, "run_id": "x", "min_read_quality": 9.0, "before_filter": {"reads": 10 ** 6, "bases": 10 ** 9},
            "after_filter": {"reads": len(reads), "bases": sum(length for length, _ in reads),
                             "by_length": steps(0), "by_quality": steps(1)}}


def flagstat(primary, mapped, supplementary=0, failed=0):
    def counts(primary, mapped, supplementary):
        return {"total": primary + supplementary, "primary": primary, "supplementary": supplementary,
                "mapped": mapped + supplementary, "primary mapped": mapped}
    return {"QC-passed reads": counts(primary, mapped, supplementary), "QC-failed reads": counts(failed, failed, 0)}


def measure(counts, *runs):
    with tempfile.TemporaryDirectory() as work:
        for number, reads in enumerate(runs):
            Path(work, f"run_{number}.json").write_text(json.dumps(run_metrics(reads)))
        Path(work, "counts.json").write_text(json.dumps(counts))
        samtools = Path(work, "samtools")
        samtools.write_text('#!/bin/sh\n[ "$1" = --version-only ] && echo 1.25+htslib-1.25 || cat counts.json\n')
        samtools.chmod(0o755)
        python = Path(work, "python")
        python.symlink_to(sys.executable)
        script = build([f"R{number}" for number, _ in enumerate(runs)]).targets["read_qc"].spec
        assert script.startswith(LAUNCH), script
        subprocess.run(["bash", "-ec", script.removeprefix(LAUNCH)], cwd=work, check=True,
                       env=os.environ | {"PATH": f"{work}:{os.environ['PATH']}"})
        assert json.loads(Path(work, "versions.json").read_text())["samtools"] == "1.25"
        document = json.loads(Path(work, "metrics.json").read_text())
    assert schema_problems(document, QC_METRICS_SCHEMA) == []
    assert all(entry["reason"] is None for entry in document["metrics"])
    return {entry["metric"]: entry["value"] for entry in document["metrics"]}


class ReadQcTests(unittest.TestCase):
    def test_runs_are_combined_from_their_steps(self):
        """Worked by hand. The runs alone have an N50 of 3000 and 500, and a median quality of 20 and 10.

        Together they have 8000 bases: 3000 in the longest read, and 5000 in the three longest. So the N50 is 1000.
        One of the 9 reads reaches a quality of 20, and 5 reach 15.
        """
        first = [(3000, 20.0), (1000, 15.0)]
        second = [(1000, 15.0), *[(500, 15.0)] * 2, *[(500, 10.0)] * 4]
        self.assertEqual(measure(flagstat(9, 7, supplementary=3), first, second), {
            "read_n50": 1000, "median_read_quality": 15.0, "yield_bases": 8000, "reads": 9, "aligned_reads": 7, "missing_reads": 0})

    def test_a_run_without_reads_changes_nothing(self):
        reads = [(500, 20.0), (300, 12.0)]
        self.assertEqual(measure(flagstat(2, 2), reads, []), measure(flagstat(2, 2), reads))

    def test_reads_that_were_lost_or_added_are_counted(self):
        reads = [(500, 20.0)] * 4
        for primary, missing in ((3, 1), (4, 0), (6, -2)):
            with self.subTest(primary=primary):
                self.assertEqual(measure(flagstat(primary, 2, supplementary=9), reads)["missing_reads"], missing)
        self.assertEqual(measure(flagstat(3, 3, failed=1), reads)["missing_reads"], 0)

    def test_a_sample_without_reads_has_metrics_of_zero(self):
        self.assertEqual(set(measure(flagstat(0, 0), []).values()), {0})


class DefinitionTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(runs=()), lambda: RunMetrics({"R1": None}), lambda: Resources(cores=0),
                              lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["read_qc"].stage_as, {
            "alignment.bam": "/align/alignment.bam", "run_0.json": "/intake/R1/metrics.json", "run_1.json": "/intake/R2/metrics.json"})
        self.assertEqual(set(task.retained), {"metrics", "versions"})

    def test_only_cores_and_the_number_of_runs_change_the_command(self):
        def command(*args, **options):
            return build(*args, **options).targets["read_qc"].spec

        self.assertEqual(command(), command(resources=Resources(memory="4g", walltime="12:00:00")))
        self.assertNotEqual(command(), command(resources=Resources(cores=1)))
        self.assertNotEqual(command(), command(["R1"]))
