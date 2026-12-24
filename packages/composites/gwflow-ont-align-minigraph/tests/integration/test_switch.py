"""The projection to GRCh38 is a pilot, and can be switched off."""

from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
WITHOUT_PROJECTION = PROFILE.replace("projection = true", "projection = false")
ALIGNMENT = {"align__S1.A2", "align__S1.A2/align"}


@pytest.mark.parametrize("profile, tasks", [
    (PROFILE, ALIGNMENT | {"align__S1.A2/project"}),
    (WITHOUT_PROJECTION, ALIGNMENT),
])
def test_the_projection_is_planned_only_when_it_is_on(run_directory, profile, tasks):
    run = run_directory(EXAMPLE, files={"profile.toml": profile})
    run.env["WORKFLOW_SIF"] = str(run.placeholder_image())
    assert run.plan().keys() == tasks | {"index__tiny"}
