"""The karyotype from constructed window depths. The command of the Task runs here without Apptainer."""

import gzip
import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_karyotype import KaryotypeParameters, NotMeasured, Resources, WindowDepths, karyotype
from gwflow_ont_samples import KARYOTYPE_SCHEMA, QC_METRICS_SCHEMA, schema_problems

LAUNCH = "micromamba run -p /opt/conda/envs/runtime python "
AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
FEMALE = dict.fromkeys(AUTOSOMES, 30.0) | {"chrX": 30.0, "chrY": 0.0}
MALE = FEMALE | {"chrX": 15.0, "chrY": 15.0}


def build(depths=WindowDepths("/depth/depth.regions.bed.gz"), deviation=0.25, depth=2, **options):
    return karyotype(depths=depths, parameters=KaryotypeParameters(deviation, depth), **({"image": "/local/example.sif"} | options))


def estimate(windows, umask=-1, **options):
    """The two documents for (chromosome, depth) rows, or for a mapping with the depth of all windows of a chromosome."""
    if isinstance(windows, dict):
        windows = [(chromosome, depth) for chromosome, depth in windows.items() for _ in range(3)]
    with tempfile.TemporaryDirectory() as work:
        lines = "".join(f"{chromosome}\t{number}000\t{number}999\t{depth}\n" for number, (chromosome, depth) in enumerate(windows))
        Path(work, "windows.bed.gz").write_bytes(gzip.compress(lines.encode()))
        command = build(**options).targets["karyotype"].spec
        assert LAUNCH in command, command
        result = subprocess.run(["bash", "-ec", command.replace(LAUNCH, f"{shlex.quote(sys.executable)} ")], cwd=work, check=True,
                                capture_output=True, umask=umask)
        # Other users can often read job logs, and a karyotype is a finding.
        assert result.stdout + result.stderr == b"", result
        documents = [Path(work, name) for name in ("karyotype.json", "metrics.json")]
        assert not any(path.stat().st_mode & 0o007 for path in documents)
        found, metrics = (json.loads(path.read_text()) for path in documents)
        assert json.loads(Path(work, "versions.json").read_text())["python"].startswith("3.12.")
    assert schema_problems(found, KARYOTYPE_SCHEMA) == [] and schema_problems(metrics, QC_METRICS_SCHEMA) == []
    return found, {entry["metric"]: (entry["value"], entry["reason"]) for entry in metrics["metrics"]}


class KaryotypeTests(unittest.TestCase):
    def test_whole_chromosomes(self):
        for depths, expected, sex_chromosomes, sex in (
            (FEMALE, "46,XX", "XX", "female"),
            (MALE, "46,XY", "XY", "male"),
            (MALE | {"chr21": 45.0}, "47,XY,+21", "XY", "male"),
            (FEMALE | {"chr13": 45.0, "chr21": 15.0}, "46,XX,+13,-21", "XX", "female"),
            (FEMALE | {"chr21": 60.0}, "48,XX,+21,+21", "XX", "female"),
            (FEMALE | {"chrX": 15.0}, "45,X", "X", "female"),
            (FEMALE | {"chrY": 15.0}, "47,XXY", "XXY", "male"),
            (MALE | {"chrY": 30.0}, "47,XYY", "XYY", "male"),
            (FEMALE | {"chrX": 45.0}, "47,XXX", "XXX", "female"),
            (MALE | {"chrX": 18.0, "chrY": 12.0}, "46,XY", "XY", "male"),  # 1.2 and 0.8 copies
        ):
            with self.subTest(expected=expected):
                found, metrics = estimate(depths)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"], found["reason"]), (expected, sex_chromosomes, None))
                self.assertEqual((metrics["karyotype"], metrics["sex"]), ((expected, None), (sex, None)))
                self.assertEqual(found["autosome_depth"], 30.0)

    def test_a_depth_between_whole_copies_is_not_confident(self):
        """An autosome leaves the sex chromosomes known, and the other way round."""
        for depths, sex_chromosomes, sex, reason in (
            (MALE | {"chr8": 36.0}, "XY", "male", "chr8 has 2.4 copies"),
            (MALE | {"chrY": 6.0}, "not_confident", None, "chrY has 0.4 copies"),
            (FEMALE | {"chrX": 24.0}, "not_confident", "female", "chrX has 1.6 copies"),
            (MALE | {"chrX": 0.0}, "not_confident", "male", "no copy of chrX"),
        ):
            with self.subTest(reason=reason):
                found, metrics = estimate(depths)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", sex_chromosomes))
                self.assertIn(reason, found["reason"])
                self.assertEqual(metrics["karyotype"], (None, found["reason"]))
                self.assertEqual(metrics["sex"][0], sex)
                self.assertEqual(metrics["sex"][1] is None, sex is not None)

    def test_the_median_ignores_a_few_windows_with_another_depth(self):
        windows = [(chromosome, depth) for chromosome, depth in MALE.items() for depth in (depth, depth, 0.0, depth, 900.0)]
        found, _ = estimate(windows)
        self.assertEqual(found["karyotype"], "46,XY")

    def test_the_parameters_decide_what_is_confident(self):
        slightly = MALE | {"chr8": 33.0}  # 2.2 copies
        self.assertEqual(estimate(slightly, deviation=0.25)[0]["karyotype"], "46,XY")
        self.assertEqual(estimate(slightly, deviation=0.1)[0]["karyotype"], "not_confident")
        self.assertEqual(estimate(MALE, depth=30)[0]["karyotype"], "46,XY")
        found, metrics = estimate(MALE, depth=30.5)
        self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", "not_confident"))
        self.assertIn("below 30.5", found["reason"])
        self.assertIsNone(metrics["sex"][0])

    def test_what_cannot_be_measured_has_a_reason(self):
        empty = dict.fromkeys(MALE, 0.0)
        without_y = {chromosome: depth for chromosome, depth in FEMALE.items() if chromosome != "chrY"}
        for windows, options, reason in (
            (empty, {}, "The median depth of the autosomes is 0.0, below 2"),
            (without_y, {}, "There are no windows on chrY"),
            ([("chr20", 30.0)], {}, "There are no windows on chr1, chr2, "),
            ([], {"depths": NotMeasured("The bundle has no windows.")}, "The bundle has no windows."),
        ):
            with self.subTest(reason=reason):
                found, metrics = estimate(windows, **options)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", "not_confident"))
                self.assertTrue(found["reason"].startswith(reason), found["reason"])
                self.assertEqual(set(metrics.values()), {(None, found["reason"])})
                self.assertTrue(all(row["copies"] is None for row in found["chromosomes"]))

    def test_the_copies_of_each_chromosome_are_listed(self):
        found, metrics = estimate(MALE | {"chrY": 12.6})
        self.assertEqual(len(found["chromosomes"]), 24)
        self.assertEqual(found["chromosomes"][-2:], [{"chromosome": "chrX", "depth": 15.0, "copies": 1.0},
                                                     {"chromosome": "chrY", "depth": 12.6, "copies": 0.84}])
        self.assertEqual((metrics["x_copies"], metrics["y_copies"]), ((1.0, None), (0.84, None)))

    def test_other_users_can_never_read_the_karyotype(self):
        for umask in (0o002, 0o022, 0o077):
            with self.subTest(umask=oct(umask)):
                estimate(MALE, umask=umask)  # It checks the modes.


class DefinitionTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(deviation=0.5), lambda: build(deviation=0), lambda: build(depth=0), lambda: build(depth="2"),
                              lambda: build(depth=float("nan")), lambda: WindowDepths(None), lambda: NotMeasured(""),
                              lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build("/depth/depth.regions.bed.gz")

    def test_staged_input_and_results(self):
        task = build()
        self.assertEqual(task.targets["karyotype"].stage_as, {"windows.bed.gz": "/depth/depth.regions.bed.gz"})
        self.assertEqual(set(task.retained), {"karyotype", "metrics", "versions"})
        self.assertEqual(build(NotMeasured("No windows.")).inputs, [])

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["karyotype"].spec

        self.assertNotEqual(command(), command(deviation=0.2))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
