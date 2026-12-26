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


def build(depths=WindowDepths("/depth/depth.regions.bed.gz"), deviation=0.25, depth=2, bin_size=1000, quantile=0.25, **options):
    return karyotype(depths=depths, parameters=KaryotypeParameters(deviation, depth, bin_size, quantile), **({"image": "/local/example.sif"} | options))


def estimate(windows, umask=-1, **options):
    """The two documents for windows given as (chromosome, length, depth).

    In a mapping, each chromosome has 20 windows of 1000 bases. Its value is their depth, or a list with (number of windows, depth).
    """
    if isinstance(windows, dict):
        windows = [(chromosome, 1000, depth) for chromosome, parts in windows.items()
                   for number, depth in (parts if isinstance(parts, list) else [(20, parts)]) for _ in range(number)]
    with tempfile.TemporaryDirectory() as work:
        lines = "".join(f"{chromosome}\t{number}0000\t{number}{length:04}\t{depth}\n" for number, (chromosome, length, depth) in enumerate(windows))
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
        for depths, expected, sex_chromosomes in (
            (FEMALE, "46,XX", "XX"),
            (MALE, "46,XY", "XY"),
            (MALE | {"chr21": 45.0}, "47,XY,+21", "XY"),
            (FEMALE | {"chr13": 45.0, "chr21": 15.0}, "46,XX,+13,-21", "XX"),
            (FEMALE | {"chr21": 60.0}, "48,XX,+21,+21", "XX"),
            (FEMALE | {"chrX": 15.0}, "45,X", "X"),
            (FEMALE | {"chrY": 15.0}, "47,XXY", "XXY"),
            (MALE | {"chrY": 30.0}, "47,XYY", "XYY"),
            (FEMALE | {"chrX": 45.0}, "47,XXX", "XXX"),
            (MALE | {"chrX": 18.0, "chrY": 12.0}, "46,XY", "XY"),  # 1.2 and 0.8 copies
        ):
            with self.subTest(expected=expected):
                found, metrics = estimate(depths)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"], found["reason"]), (expected, sex_chromosomes, None))
                self.assertEqual(metrics["karyotype"], (expected, None))
                self.assertEqual(found["autosome_depth"], 30.0)

    def test_a_depth_between_whole_copies_is_not_confident(self):
        """An autosome leaves the sex chromosomes known, and the other way round."""
        for depths, sex_chromosomes, reason in (
            (MALE | {"chr8": 36.0}, "XY", "chr8 has 2.4 copies"),
            (MALE | {"chrY": 6.0}, "not_confident", "chrY has 0.4 copies"),
            (FEMALE | {"chrX": 24.0}, "not_confident", "chrX has 1.6 copies"),
            (MALE | {"chrX": 0.0}, "not_confident", "no copy of chrX"),
        ):
            with self.subTest(reason=reason):
                found, metrics = estimate(depths)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", sex_chromosomes))
                self.assertIn(reason, found["reason"])
                self.assertEqual(metrics["karyotype"], (None, found["reason"]))

    def test_a_part_of_a_chromosome_with_other_copies_makes_it_unclear(self):
        """Every chromosome has 20 bins, so its quartiles lie at the ranks 5.75 and 15.25. A change of 5 bins stays invisible, and one of 6 is found."""
        for name, depths, sex_chromosomes, reason in (
            # An isochromosome Xq: one copy of Xp, and three of Xq. The median alone would say XXX.
            ("i(Xq)", FEMALE | {"chrX": [(8, 15.0), (12, 45.0)]}, "not_confident",
             "A part of chrX differs from the rest. The copies in its bins: median 3, 25% quantile 1, 75% quantile 3."),
            # The median alone would say X.
            ("a man without most of Yq", MALE | {"chrY": [(7, 15.0), (13, 0.0)]}, "not_confident",
             "A part of chrY differs from the rest. The copies in its bins: median 0, 25% quantile 0, 75% quantile 1."),
            ("a mosaic loss of chrX", FEMALE | {"chrX": 22.5}, "not_confident",
             "chrX has 1.5 copies, which is not near a whole number. The copies in its bins: median 1.5, 25% quantile 1.5, 75% quantile 1.5."),
            ("a gain of 5 bins", MALE | {"chr9": [(15, 30.0), (5, 45.0)]}, "XY", None),
            ("a gain of 6 bins", MALE | {"chr9": [(14, 30.0), (6, 45.0)]}, "XY",
             "A part of chr9 differs from the rest. The copies in its bins: median 2, 25% quantile 2, 75% quantile 3."),
            ("a loss of 5 bins", FEMALE | {"chrX": [(5, 15.0), (15, 30.0)]}, "XX", None),
            ("a loss of 6 bins", FEMALE | {"chrX": [(6, 15.0), (14, 30.0)]}, "not_confident",
             "A part of chrX differs from the rest. The copies in its bins: median 2, 25% quantile 1, 75% quantile 2."),
        ):
            with self.subTest(name):
                found, _ = estimate(depths)
                self.assertEqual((found["sex_chromosomes"], found["reason"]), (sex_chromosomes, reason))
                self.assertEqual(found["karyotype"] == "not_confident", reason is not None)

    def test_neighboring_windows_are_joined_so_that_chance_in_single_ones_does_not_count(self):
        """Half of the windows have no read, and the others twice the depth. With 750 and 250 bases, a bin has 40 * 0.75 = 30."""
        for windows, bins in (
            ([(500, 60.0), (500, 0.0)] * 20, 20),
            ([(750, 40.0), (250, 0.0)] * 20, 20),
            ([(500, 60.0), (500, 0.0)] * 20 + [(400, 30.0)], 20),  # The rest is too short for a bin of its own.
            ([(100, 30.0)], 1),
        ):
            with self.subTest(windows=windows[:2]):
                found, _ = estimate([(chromosome, length, depth * share / 30) for chromosome, share in FEMALE.items() for length, depth in windows])
                self.assertEqual(found["karyotype"], "46,XX")
                self.assertEqual({row["bins"] for row in found["chromosomes"]}, {bins})
        # One window in each bin leaves chance alone.
        found, _ = estimate([(chromosome, 500, depth) for chromosome in FEMALE for depth in (60.0, 0.0) * 20], bin_size=500)
        self.assertEqual(found["karyotype"], "not_confident")

    def test_the_parameters_decide_what_is_confident(self):
        slightly = MALE | {"chr8": 33.0}  # 2.2 copies
        self.assertEqual(estimate(slightly, deviation=0.25)[0]["karyotype"], "46,XY")
        self.assertEqual(estimate(slightly, deviation=0.1)[0]["karyotype"], "not_confident")
        self.assertEqual(estimate(MALE, depth=30)[0]["karyotype"], "46,XY")
        found, _ = estimate(MALE, depth=30.5)
        self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", "not_confident"))
        self.assertIn("below 30.5", found["reason"])

    def test_what_cannot_be_measured_has_a_reason(self):
        empty = dict.fromkeys(MALE, 0.0)
        without_y = {chromosome: depth for chromosome, depth in FEMALE.items() if chromosome != "chrY"}
        for windows, options, reason in (
            (empty, {}, "The median depth of the autosomes is 0.0, below 2"),
            (without_y, {}, "There are no windows on chrY"),
            ([("chr20", 1000, 30.0)], {}, "There are no windows on chr1, chr2, "),
            ([], {"depths": NotMeasured("The bundle has no windows.")}, "The bundle has no windows."),
        ):
            with self.subTest(reason=reason):
                found, metrics = estimate(windows, **options)
                self.assertEqual((found["karyotype"], found["sex_chromosomes"]), ("not_confident", "not_confident"))
                self.assertTrue(found["reason"].startswith(reason), found["reason"])
                self.assertEqual(metrics, {"karyotype": (None, found["reason"])})
                self.assertTrue(all(row["copies"] is row["whole_copies"] is None for row in found["chromosomes"]))

    def test_the_copies_of_each_chromosome_are_listed(self):
        """The verdict repeats the metrics, so that a reviewer can tell a mosaic from a change of one part."""
        found, metrics = estimate(MALE | {"chrY": [(8, 12.6), (12, 15.6)]})
        self.assertEqual(len(found["chromosomes"]), 24)
        self.assertEqual(found["chromosomes"][-2:], [
            {"chromosome": "chrX", "depth": 15.0, "bins": 20, "copies": 1.0, "low_copies": 1.0, "high_copies": 1.0, "whole_copies": 1},
            {"chromosome": "chrY", "depth": 15.6, "bins": 20, "copies": 1.04, "low_copies": 0.84, "high_copies": 1.04, "whole_copies": 1}])
        self.assertEqual(metrics.keys(), {"karyotype", *(f"{chromosome.lower()}_copies" for chromosome in MALE)})
        self.assertEqual(metrics["chry_copies"], ("median 1.04, 25% quantile 0.84, 75% quantile 1.04", None))
        # A chromosome keeps its number if another one is unclear.
        found, _ = estimate(MALE | {"chr21": 45.0, "chr8": 36.0})
        self.assertEqual({row["chromosome"]: row["whole_copies"] for row in found["chromosomes"] if row["whole_copies"] != 2}, {"chr21": 3, "chr8": None, "chrX": 1, "chrY": 1})
        _, metrics = estimate(MALE, quantile=0.125)
        self.assertEqual(metrics["chr1_copies"], ("median 2, 12.5% quantile 2, 87.5% quantile 2", None))

    def test_other_users_can_never_read_the_karyotype(self):
        for umask in (0o002, 0o022, 0o077):
            with self.subTest(umask=oct(umask)):
                estimate(MALE, umask=umask)  # It checks the modes.


class DefinitionTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(deviation=0.5), lambda: build(deviation=0), lambda: build(depth=0), lambda: build(depth="2"),
                              lambda: build(bin_size=0), lambda: build(bin_size=0.5), lambda: build(quantile=0), lambda: build(quantile=0.5),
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
