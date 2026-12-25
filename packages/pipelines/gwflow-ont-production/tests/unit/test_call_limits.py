"""The limits of the science profile for the gate after the callers, at the edge of each range. The expected outcomes were written by hand."""

import pytest
from gwflow_ont_gated_calls import GateParameters
from gwflow_ont_gated_calls.rules import call_rules
from gwflow_ont_science_profile import provisional_parameters, science_parameters
from judged import judge, metric

# HG003, as DeepVariant 1.10.0 called him from nanopore reads
LOST = "autosomes_without_snvs", "longcalld_autosomes_without_snvs"
GOOD = dict.fromkeys(LOST, 0) | {"snvs": 4_400_475, "ti_tv_ratio": 1.744, "het_hom_ratio": 1.118, "chrx_difference_from_karyotype": 0.034}


def outcomes(**changes):
    """The outcome of each check that did not pass."""
    parameters = GateParameters(**science_parameters("calls_gate"), provisional=provisional_parameters("calls_gate"))
    metrics = [metric(name, value, None if value is not None else "Not measured") for name, value in (GOOD | changes).items()]
    written, verdict, _ = judge(call_rules(parameters), metrics, private=True)
    assert written.returncode == 0, written.stderr
    # The benchmark has validated no limit yet. A lost chromosome is an error by definition, so its limit is no value of the profile.
    assert {check["metric"] for check in verdict["checks"] if not check["provisional"]} == {*LOST}
    return {check["metric"]: check["outcome"] for check in verdict["checks"] if check["outcome"] != "pass"}


@pytest.mark.parametrize("name, value, outcome", [
    ("autosomes_without_snvs", 1, "stop"), ("longcalld_autosomes_without_snvs", 1, "stop"),
    ("snvs", 0, "stop"), ("snvs", 1, None), ("snvs", 5_700_000, None), ("snvs", 5_700_001, "flag"), ("snvs", 8_000_000, "flag"), ("snvs", 8_000_001, "stop"),
    ("ti_tv_ratio", 1.1999, "stop"), ("ti_tv_ratio", 1.2, "flag"), ("ti_tv_ratio", 1.5999, "flag"), ("ti_tv_ratio", 1.6, None),
    ("ti_tv_ratio", 2.3, None), ("ti_tv_ratio", 2.3001, "flag"), ("ti_tv_ratio", 3.0, "flag"), ("ti_tv_ratio", 3.0001, "stop"),
    ("het_hom_ratio", 0, "flag"), ("het_hom_ratio", 0.7999, "flag"), ("het_hom_ratio", 0.8, None), ("het_hom_ratio", 2.5, None),
    ("het_hom_ratio", 2.5001, "flag"), ("het_hom_ratio", 100, "flag"),
    ("chrx_difference_from_karyotype", 0.5, None), ("chrx_difference_from_karyotype", 0.5001, "flag"), ("chrx_difference_from_karyotype", 9, "flag"),
])
def test_the_edge_of_each_range(name, value, outcome):
    assert outcomes(**{name: value}) == ({name: outcome} if outcome else {})


@pytest.mark.parametrize("honest", [
    # The lowest and the highest values among 20 public nanopore callsets of five groups of populations
    {"snvs": 4_300_891, "ti_tv_ratio": 1.757, "het_hom_ratio": 1.449}, {"snvs": 5_183_930, "ti_tv_ratio": 1.869, "het_hom_ratio": 2.197},
    {"chrx_difference_from_karyotype": 0.259},
    # A shallow sample, from which a caller gets a small part of the variants
    {"snvs": 100_000},
])
def test_no_published_human_genome_is_flagged(honest):
    assert outcomes(**honest) == {}


def test_a_sample_with_too_few_variants_for_a_ratio_is_not_assessed_and_never_stopped():
    assert outcomes(snvs=500, ti_tv_ratio=None, het_hom_ratio=None, chrx_difference_from_karyotype=None) == dict.fromkeys(
        ["ti_tv_ratio", "het_hom_ratio", "chrx_difference_from_karyotype"], "not_assessed")
