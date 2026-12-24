"""The verdict of the required CI check, from its command line."""

import json
import os
import subprocess
import sys

import pytest
from workspace import ROOT


def gate(needs):
    # The check runs with the runner's own Python, which has no third-party packages.
    return subprocess.run([sys.executable, "-I", "-S", ROOT / "scripts/gate.py"], text=True, capture_output=True,
                          env=os.environ | {"NEEDS": needs if isinstance(needs, str) else json.dumps(needs)})


def results(selection='[{"package": "gwflow-ont-mapper", "image": null}]', **changed):
    """The `needs` context of a passing pull request, with other results for some jobs."""
    outcome = {"classify": "success", "repository": "success", "packages": "success"} | changed
    needs = {job: {"result": result, "outputs": {}} for job, result in outcome.items()}
    needs["classify"]["outputs"] = {} if selection is None else {"packages": selection}
    return needs


def test_it_passes_when_every_selected_job_passed():
    assert gate(results()).returncode == 0


@pytest.mark.parametrize("job", ["classify", "repository", "packages"])
@pytest.mark.parametrize("result", ["failure", "cancelled", "skipped"])
def test_it_fails_when_a_selected_job_did_not_pass(job, result):
    checked = gate(results(**{job: result}))
    assert checked.returncode == 1
    assert f"{job}: {result}, expected success" in checked.stdout


def test_the_package_job_may_be_skipped_only_when_no_package_is_selected():
    assert gate(results("[]", packages="skipped")).returncode == 0
    for result in ("failure", "cancelled", "success"):
        checked = gate(results("[]", packages=result))
        assert checked.returncode == 1
        assert f"packages: {result}, expected skipped" in checked.stdout


@pytest.mark.parametrize("selection", [None, "", "null", "{}", "[", " "])
def test_a_missing_or_unreadable_selection_never_excuses_a_skipped_job(selection):
    assert gate(results(selection, packages="skipped")).returncode == 1


@pytest.mark.parametrize("needs", ["", "{}", "null"])
def test_missing_results_fail(needs):
    assert gate(needs).returncode == 1
