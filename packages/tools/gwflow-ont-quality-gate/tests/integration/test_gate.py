"""What a stop does to its own sample, and to another one."""

import json
from pathlib import Path

import pytest

# The stated sex and the findings of both samples. They must not reach a file that every user can read.
PRIVATE = b"female", b"47,XXY", b"46,XX"


def metrics(depth):
    """The metrics of a sample with a finding that differs from its referral."""
    values = {"mean_depth": depth, "karyotype": "47,XXY", "sex": "male"}
    return {"schema_version": 1, "metrics": [{"metric": name, "value": value, "reason": None} for name, value in values.items()]}


@pytest.fixture
def run(run_directory, runtime_image):
    """Two samples after a run. The first one was stopped."""
    run = run_directory(Path(__file__).with_name("two_samples.py"), env={"WORKFLOW_SIF": runtime_image("gwflow-ont-quality-gate")},
                        files={"samples.json": {"S1": "female", "S2": "female"}, "S1.json": metrics(12), "S2.json": metrics(34)})
    run.run()
    with pytest.raises(AssertionError, match="QUALITY STOP: Sample S1 did not pass the test gate"):
        run.wait("gated__S1")
    run.wait("use__S2")
    return run


def test_a_stop_keeps_its_verdict_and_holds_back_only_its_own_sample(run):
    retained = {str(path.relative_to(run.results)) for path in run.results.rglob("*.json")}
    assert {"S1/gated/verdict/verdict.json", "S2/gated/verdict/verdict.json", "S2/use/used.json"} <= retained
    assert not any(path.startswith("S1/use") for path in retained)
    outcomes = [json.loads((run.results / f"{key}/gated/verdict/verdict.json").read_text())["outcome"] for key in ("S1", "S2")]
    assert outcomes == ["stop", "flag"]
    rows = run.status(details=True)
    assert [job["state"] for job in rows["gated__S1/gate"]["jobs"] if job["name"].endswith("__gate")] == ["failed"]
    assert rows["use__S1"]["next_action"] != "reuse"


def test_other_users_can_read_neither_the_findings_nor_what_the_referral_states(run):
    """This covers job logs, submitted scripts, and gwflow's own records, whatever directory they are in."""
    ours = {run.path / name for name in ("samples.json", "S1.json", "S2.json", "workflow.py")}
    files = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink() and path not in ours]
    logs = [path for path in files if b"QUALITY STOP" in path.read_bytes()]
    assert any(path.stat().st_mode & 0o004 for path in logs), "No job log was found, or the umask of this test closes them"
    leaks = [str(path.relative_to(run.path)) for path in files
             if path.stat().st_mode & 0o004 and any(value in path.read_bytes() for value in PRIVATE)]
    assert leaks == []
