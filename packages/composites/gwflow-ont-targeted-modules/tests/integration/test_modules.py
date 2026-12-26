"""Which modules run, what blocks what follows, and what the results say about a module that does not run."""

import json
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
WORKFLOW = (EXAMPLE / "workflow.py").read_text()
CHILDREN = "mitoscope", "homozygosity", "unassessed"
MODULES = "modules__S1.A3"
KMERS = {"MT.kmc_pre": b"unused", "MT.kmc_suf": b"unused"}


def without(*modules):
    text = PROFILE
    for module in modules:
        assert f"with_{module} = true" in text
        text = text.replace(f"with_{module} = true", f"with_{module} = false")
    return text


def images(paths):
    return "\n[images]\n" + "".join(f'{child} = "{path}"\n' for child, path in paths.items())


@pytest.mark.parametrize("profile, workflow, children", [
    (PROFILE, WORKFLOW, {*CHILDREN}),
    (without("mitoscope"), WORKFLOW, {"homozygosity", "unassessed"}),
    (without("homozygosity"), WORKFLOW, {"mitoscope", "unassessed"}),
    (PROFILE, WORKFLOW.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), {"homozygosity", "unassessed"}),
], ids=["everything", "without MitoScope", "without homozygosity", "without the k-mers of MitoScope"])
def test_everything_after_the_modules_waits_for_each_of_them(run_directory, profile, workflow, children):
    """The composite is complete only with all its children. So a module that crashes stops what takes a result from it."""
    run = run_directory(EXAMPLE, files={"workflow.py": workflow} | KMERS)
    run.write("profile.toml", profile + images(dict.fromkeys(CHILDREN, run.placeholder_image())))
    assert run.plan() == dict.fromkeys({MODULES} | {f"{MODULES}/{child}" for child in children}, "run")
    assert run.dependencies()[MODULES] == {f"{MODULES}/{child}" for child in children}


def test_a_module_that_does_not_run_says_so_for_each_locus(run_directory, runtime_image):
    profile = without("homozygosity") + images({child: runtime_image(f"gwflow-ont-{child}") for child in CHILDREN})
    run = run_directory(EXAMPLE, files={"workflow.py": WORKFLOW.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), "profile.toml": profile} | KMERS)
    run.run()
    run.wait()
    found = {path.stem: json.loads(path.read_text()) for path in (run.results / "S1/A3/modules/unassessed").glob("*.json") if path.stem != "versions"}
    assert found.keys() == {"mitoscope", "homozygosity", "never_assessed"}
    for name, document in found.items():
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == [] and (document["module"], document["sample"]) == (name, "S1")
        assert document["loci"] and all(locus["state"] == "not_assessed" for locus in document["loci"])
    reasons = {name: {tuple(locus["not_assessed"].values()) for locus in document["loci"]} for name, document in found.items()}
    assert reasons["mitoscope"] == {("switched_off", "The reference bundle has no mitoscope_kmers_suf.")}
    assert reasons["homozygosity"] == {("switched_off", "The science profile of this pipeline switches this module off.")}
    (cause, reason), = reasons["never_assessed"]
    assert cause == "always" and "nearly the same" in reason
    assert [locus["name"] for locus in found["never_assessed"]["loci"]] == ["SMN1_SMN2", "PMS2", "GBA1"]
