import unittest
from dataclasses import replace
from types import SimpleNamespace

from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters
from gwflow_ont_gated_calls import CallerParameters, CallReferences, GateParameters, gated_calls
from gwflow_ont_gated_calls.rules import call_rules
from gwflow_ont_longcalld import CallParameters, Reference
from gwflow_ont_samples import AlignedSample
from gwflow_ont_sv_evidence import SvParameters, SvReferences
from judged import judge, metric

LIMITS = GateParameters(min_callable_genotype_quality=20, min_snvs_for_ratios=1000, flag_many_snvs=600, stop_many_snvs=800, stop_low_ti_tv=1.2,
                        flag_low_ti_tv=1.6, flag_high_ti_tv=2.3, stop_high_ti_tv=3.0, flag_low_het_hom=0.8, flag_high_het_hom=2.5, flag_chrx_difference=0.5)
FASTA, FAI, PAR = "/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/par.bed"
REFERENCES = CallReferences(
    deepvariant=CallingReference(FASTA, FAI, {"chr1": 9000, "chrX": 9000}, PAR), longcalld=Reference(FASTA, FAI),
    sv=SvReferences(FASTA, FAI, "/bundle/repeats.bed", "/bundle/graph.gfa", PAR), cnv=CnvReferences(FASTA, FAI, "/bundle/bins.rda", PAR))
SAME = {"min_mapping_quality": 20, "min_sv_length": 50}
CALLERS = CallerParameters(
    deepvariant=DeepVariantParameters("ONT_R104", 2),
    longcalld=CallParameters(**SAME, min_base_quality=10, min_depth=5, min_alt_reads=2, min_alt_fraction=0.2, caller_min_sv_length=30, min_mosaic_reads=2,
                             min_mosaic_mei_reads=1, max_mosaic_in_window=5, mosaic_window=1000),
    sv=SvParameters.from_profile({
        "sniffles2": SAME | {"min_support": "auto"}, "svpg": SAME | {"min_support": 2, "max_sv_length": 100000},
        "cutesv": SAME | {"min_support": 5, "max_sv_length": 100000, "max_cluster_bias_ins": 100, "diff_ratio_merging_ins": 0.3,
                          "max_cluster_bias_del": 100, "diff_ratio_merging_del": 0.3},
        "consensus": {"min_sv_length": 50, "max_distance": 500, "min_sequence_similarity": 0.95, "min_size_similarity": 0.95,
                      "max_breakend_distance": 100, "max_genotyped_length": 10000, "min_genotype_mapping_quality": 5}}),
    cnv=CnvParameters.from_profile({
        "with_spectre": False, "coverage": {"min_mapping_quality": 20}, "spectre": {"bin_size": 1000, "min_length": 100000},
        "qdnaseq": {"min_mapping_quality": 37, "segment_alpha": 1e-10, "segment_undo_sd": 1.0, "loss_below": 1.5, "gain_above": 2.5},
        "cnvpytor": {"bin_size": 1000, "max_p_value": 0.001, "max_low_mapq_fraction": 0.5, "max_gap_fraction": 0.5}, "merge": {"min_overlap": 0.5}}))
ONE = {"memory": "1g", "walltime": "00:10:00"}
RESOURCES = {"deepvariant": ONE, "longcalld": ONE, "sv": dict.fromkeys(["sniffles2", "cutesv", "svpg", "consensus"], ONE),
             "cnv": dict.fromkeys(["qdnaseq", "cnvpytor", "merge"], ONE), "counts": ONE, "verdict": ONE, "gate": ONE}
IMAGES = {child: dict.fromkeys(options, "/local/a.sif") if child in ("sv", "cnv") else "/local/a.sif" for child, options in RESOURCES.items()}
GOOD = {"snvs": 500, "autosomes_without_snvs": 0, "longcalld_autosomes_without_snvs": 0, "ti_tv_ratio": 1.8, "het_hom_ratio": 1.5, "chrx_difference_from_karyotype": 0.1}


def build(**options):
    return gated_calls(**{
        "sample": "S1", "alignment": AlignedSample("S1.A3", "/results/S1.bam", "/results/S1.bam.bai"), "karyotype": "/results/karyotype.json",
        "references": REFERENCES, "callers": CALLERS, "parameters": LIMITS, "resources": RESOURCES, "images": IMAGES} | options)


class GatedCallsTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: replace(REFERENCES, longcalld=Reference("/other/genome.fa", FAI)), lambda: replace(LIMITS, provisional=["min_depth"]),
            lambda: build(resources={child: options for child, options in RESOURCES.items() if child != "counts"}),
            lambda: build(resources=RESOURCES | {"merge": ONE}), lambda: build(resources=RESOURCES | {"sv": {"sniffles2": ONE}}),
            lambda: build(images={"sniffles2": "/local/a.sif"}), lambda: build(parameters=replace(LIMITS, stop_many_snvs=1)),
            lambda: build(parameters=replace(LIMITS, min_snvs_for_ratios=0)),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for wrong in ({"references": SimpleNamespace()}, {"callers": None}, {"parameters": {}}, {"resources": RESOURCES | {"gate": ONE | {"partition": "gpu"}}}):
            with self.subTest(wrong=wrong), self.assertRaises(TypeError):
                build(**wrong)

    def test_what_a_caller_gets(self):
        """Every file of every caller, also from the composites, so that a clean-up after a stop removes none."""
        outputs = {
            *(f"deepvariant_{name}" for name in ("vcf", "tbi", "gvcf", "gvcf_tbi", "versions")),
            *(f"longcalld_{kind}_{name}" for kind in ("small", "sv", "mosaic") for name in ("vcf", "tbi")), "longcalld_versions",
            *(f"sv_{caller}_{name}" for caller in ("sniffles2", "cutesv", "svpg", "consensus") for name in ("vcf", "tbi", "versions")),
            "sv_consensus_raw_calls", "cnv_cnvs", "cnv_vcf", "cnv_tbi", "cnv_merge_versions",
            *(f"cnv_{caller}_{name}" for caller in ("qdnaseq", "cnvpytor") for name in ("calls", "versions")),
            "counts_metrics", "counts_versions", "verdict", "verdict_versions", "gate_versions",
        }
        self.assertLessEqual(outputs, set(build().retained))


class RuleTests(unittest.TestCase):
    """The rules of this gate on constructed metrics. The commands of the verdict and the gate run here."""

    def judged(self, changes, parameters=LIMITS):
        """The outcome, and the checks that did not pass. A value of None means that it was not measured."""
        metrics = [metric(name, value, None if value is not None else "Not measured") for name, value in (GOOD | changes).items()]
        written, verdict, gate = judge(call_rules(parameters), metrics, private=True)
        self.assertEqual(written.returncode, 0, written.stderr)
        self.assertEqual("QUALITY STOP" in gate.stderr, verdict["outcome"] == "stop", gate.stderr)
        self.verdict = verdict
        return verdict["outcome"], {check["metric"]: check["outcome"] for check in verdict["checks"] if check["outcome"] != "pass"}

    def test_a_good_sample_passes(self):
        self.assertEqual(self.judged({}), ("pass", {}))

    def test_calls_that_no_usable_sample_can_have_stop(self):
        for changes in ({"snvs": 0}, {"snvs": 801}, {"autosomes_without_snvs": 1}, {"longcalld_autosomes_without_snvs": 22}, {"ti_tv_ratio": 1.19}, {"ti_tv_ratio": 3.01}):
            with self.subTest(changes):
                self.assertEqual(self.judged(changes), ("stop", dict.fromkeys(changes, "stop")))

    def test_values_at_the_edge_are_flags(self):
        for changes in ({"snvs": 601}, {"snvs": 800}, {"ti_tv_ratio": 1.2}, {"ti_tv_ratio": 1.59}, {"ti_tv_ratio": 2.31}, {"ti_tv_ratio": 3.0},
                        {"het_hom_ratio": 2.51}, {"chrx_difference_from_karyotype": 0.51}):
            with self.subTest(changes):
                self.assertEqual(self.judged(changes), ("flag", dict.fromkeys(changes, "flag")))

    def test_related_parents_ancestry_and_an_unusual_karyotype_never_stop_a_sample(self):
        for changes in ({"het_hom_ratio": 0}, {"het_hom_ratio": 9}, {"chrx_difference_from_karyotype": 1.0}):
            with self.subTest(changes):
                self.assertEqual(self.judged(changes), ("flag", dict.fromkeys(changes, "flag")))
        self.assertIn("child of related parents", call_rules(LIMITS)["het_hom_ratio"].action)

    def test_few_variants_are_no_flag_because_their_number_changes_with_the_depth(self):
        for name in ("callable_fraction", "sv_deletions", "cnv_deletions", "longcalld_snvs"):
            with self.subTest(name):
                self.assertEqual(self.judged({"snvs": 1, name: 0}), ("pass", {}))
                self.assertEqual(self.verdict["information"], [metric(name, 0)])

    def test_a_lost_chromosome_stops_a_sample_whose_other_numbers_are_good(self):
        """Whoever decides has to learn how to find the chromosome, and which caller lost it."""
        self.judged({"autosomes_without_snvs": 1})
        check = next(check for check in self.verdict["checks"] if check["outcome"] == "stop")
        self.assertEqual((check["value"], check["provisional"]), (1, False))
        for text in ("related parents", "deepvariant/calls.vcf.gz", "longcalld_autosomes_without_snvs"):
            self.assertIn(text, check["action"])

    def test_a_check_that_did_not_run_is_not_a_pass(self):
        for name in ("ti_tv_ratio", "het_hom_ratio", "chrx_difference_from_karyotype"):
            with self.subTest(name):
                self.assertEqual(self.judged({name: None}), ("flag", {name: "not_assessed"}))

    def test_a_check_is_provisional_if_one_of_its_values_is(self):
        def provisional(*names):
            self.judged({}, parameters=replace(LIMITS, provisional=names))
            return {check["metric"] for check in self.verdict["checks"] if check["provisional"]}

        self.assertEqual(provisional(), set())
        self.assertEqual(provisional("min_snvs_for_ratios"), {"ti_tv_ratio", "het_hom_ratio", "chrx_difference_from_karyotype"})
        self.assertEqual(provisional(*(name for name in LIMITS.__dataclass_fields__ if name != "provisional")),
                         set(GOOD) - {"autosomes_without_snvs", "longcalld_autosomes_without_snvs"})
