import unittest
from dataclasses import replace

from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_gated_alignment.rules import alignment_rules
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import SampleReads
from judged import judge, metric

LIMITS = GateParameters(min_read_n50=7600, min_depth_mapping_quality=20, min_karyotype_depth=2, max_copy_deviation=0.25,
                        karyotype_bin_size=1_000_000, karyotype_bin_quantile=0.25, flag_contamination=0.01, stop_contamination=0.02)
PANEL = {"contamination_ud": "/bundle/p.UD", "contamination_mu": "/bundle/p.mu", "contamination_bed": "/bundle/p.bed"}
FILES = PANEL | {"depth_regions": "/bundle/windows.bed"}
CHILDREN = "align", "read_qc", "contamination", "depth", "karyotype", "verdict", "gate"
ONE = {"memory": "1g", "walltime": "00:10:00"}
GOOD = {"aligned_reads": 9, "missing_reads": 0, "read_n50": 20000, "mean_depth": 35, "contamination": 0.001, "karyotype": "46,XX"}


def build(files=FILES, resources=dict.fromkeys(CHILDREN, ONE), **options):
    return gated_alignment(**{
        "reads": SampleReads("S1", {"R1": "/reads/R1.bam"}), "read_metrics": RunMetrics({"R1": "/reads/R1.json"}),
        "index": ReferenceIndex("/bundle/genome.mmi", "lr:hq"), "alignment": AlignParameters("lr:hq"),
        "references": GateReferences("/bundle/genome.fa", "/bundle/genome.fa.fai", **files),
        "parameters": LIMITS, "resources": resources, "images": dict.fromkeys(CHILDREN, "/local/a.sif")} | options)


class GatedAlignmentTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: GateReferences("", "/bundle/genome.fa.fai"), lambda: build(FILES | {"contamination_mu": None}),
            lambda: replace(LIMITS, provisional=["min_depth"]),
            lambda: build(resources=dict.fromkeys(CHILDREN[1:], ONE)), lambda: build(resources=dict.fromkeys([*CHILDREN, "call"], ONE)),
            lambda: build(images={"minimap2": "/local/a.sif"}), lambda: build(parameters=replace(LIMITS, stop_contamination=0.001)),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources=dict.fromkeys(CHILDREN, ONE | {"partition": "gpu"}))

    def test_what_a_caller_gets(self):
        measured = {"contamination", "depth"}
        without = {"bam", "bai", "karyotype", "verdict", "read_qc_metrics", "karyotype_metrics"} | {
            f"{child}_versions" for child in CHILDREN if child not in measured}
        self.assertEqual(set(build(files={}).retained), without)
        self.assertEqual(set(build().retained), without | {"depth_windows"} | {
            f"{child}_{name}" for child in measured for name in ("metrics", "versions")})

    def test_a_site_profile_may_keep_or_drop_the_resources_of_a_check_without_files(self):
        fewer = dict.fromkeys(["align", "read_qc", "karyotype", "verdict", "gate"], ONE)
        for resources in (dict.fromkeys(CHILDREN, ONE), fewer):
            build(files={}, resources=resources)
        with self.assertRaisesRegex(ValueError, "Provide resources for contamination, depth"):
            build(resources=fewer)


class RuleTests(unittest.TestCase):
    """The rules of this gate on constructed metrics. The commands of the verdict and the gate run here."""

    def judged(self, changes, parameters=LIMITS):
        """The outcome, and the checks that did not pass. A value of None means that it was not measured."""
        metrics = [metric(name, value, None if value is not None else "Not measured") for name, value in (GOOD | changes).items()]
        written, verdict, gate = judge(alignment_rules(parameters), metrics)
        self.assertEqual(written.returncode, 0, written.stderr)
        self.assertEqual(gate.returncode != 0, verdict["outcome"] == "stop")
        self.assertEqual("QUALITY STOP" in gate.stderr, verdict["outcome"] == "stop", gate.stderr)
        self.verdict = verdict
        return verdict["outcome"], {check["metric"]: check["outcome"] for check in verdict["checks"] if check["outcome"] != "pass"}

    def test_a_good_sample_passes(self):
        self.assertEqual(self.judged({}), ("pass", {}))

    def test_an_unusable_sample_stops(self):
        for changes in ({"read_n50": 7500}, {"contamination": 0.021}, {"missing_reads": 1}, {"missing_reads": -1}, {"aligned_reads": 0}):
            with self.subTest(changes):
                self.assertEqual(self.judged(changes), ("stop", dict.fromkeys(changes, "stop")))

    def test_the_mean_depth_is_information_and_changes_no_outcome(self):
        for depth, reason in ((0, None), (3, None), (None, "Not measured")):
            with self.subTest(depth):
                self.assertEqual(self.judged({"mean_depth": depth}), ("pass", {}))
                self.assertEqual(self.verdict["information"], [metric("mean_depth", depth, reason)])

    def test_every_check_that_did_not_pass_has_an_action(self):
        self.judged({"read_n50": 3, "contamination": 0.015, "karyotype": None})
        for check in self.verdict["checks"]:
            with self.subTest(check["metric"]):
                self.assertEqual(check["action"] is None, check["outcome"] == "pass")

    def test_a_little_contamination_is_a_flag(self):
        self.assertEqual(self.judged({"contamination": 0.015}), ("flag", {"contamination": "flag"}))

    def test_aneuploidy_is_a_flag(self):
        for karyotype in ("47,XX,+21", "47,XXY", "45,X"):
            with self.subTest(karyotype):
                self.assertEqual(self.judged({"karyotype": karyotype}), ("flag", {"karyotype": "flag"}))

    def test_a_check_that_did_not_run_is_not_a_pass(self):
        for name in ("contamination", "karyotype"):
            with self.subTest(name):
                self.assertEqual(self.judged({name: None}), ("flag", {name: "not_assessed"}))

    def test_a_check_is_provisional_if_one_of_its_values_is(self):
        def provisional(*names):
            self.judged({}, parameters=replace(LIMITS, provisional=names))
            return {check["metric"] for check in self.verdict["checks"] if check["provisional"]}

        self.assertEqual(provisional(), set())
        for name in ("min_depth_mapping_quality", "karyotype_bin_size", "karyotype_bin_quantile"):
            self.assertEqual(provisional(name), {"karyotype"})
        self.assertEqual(provisional(*(name for name in LIMITS.__dataclass_fields__ if name != "provisional")),
                         {"read_n50", "contamination", "karyotype"})
