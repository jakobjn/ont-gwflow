"""What a stop does to its own sample, and to another one."""

import json
from pathlib import Path

import pytest


def depth(value):
    return {"schema_version": 1, "metrics": [{"metric": "mean_depth", "value": value, "reason": None}]}


def test_a_stop_keeps_its_verdict_and_holds_back_only_its_own_sample(run_directory, runtime_image):
    run = run_directory(Path(__file__).with_name("two_samples.py"), env={"WORKFLOW_SIF": runtime_image("gwflow-ont-quality-gate")},
                        files={"samples.json": ["S1", "S2"], "S1.json": depth(12), "S2.json": depth(34)})
    run.run()
    with pytest.raises(AssertionError, match="QUALITY STOP: Sample S1 did not pass the test gate"):
        run.wait("gated__S1")
    run.wait("use__S2")
    retained = {str(path.relative_to(run.results)) for path in run.results.rglob("*.json")}
    assert {"S1/gated/verdict/verdict.json", "S2/gated/verdict/verdict.json", "S2/use/used.json"} <= retained
    assert not any(path.startswith("S1/use") for path in retained)
    verdict = run.results / "S1/gated/verdict/verdict.json"
    assert json.loads(verdict.read_text())["outcome"] == "stop"
    assert verdict.stat().st_mode & 0o077 == 0  # It can hold what the referral states.
    rows = run.status(details=True)
    assert [job["state"] for job in rows["gated__S1/gate"]["jobs"] if job["name"].endswith("__gate")] == ["failed"]
    assert rows["use__S1"]["next_action"] != "reuse"
