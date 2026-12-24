"""What the intake Task does with delivered files in its real image."""

import json
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"


@pytest.fixture
def intake(run_directory, runtime_image):
    return run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-read-intake")})


def test_the_task_reads_ucram(intake):
    intake.write("run.json", intake.path / "run_as_ucram.json")
    intake.run()
    intake.wait()
    expected = json.loads((intake.path / "run.json").read_text())["records"]
    assert json.loads((intake.results / "intake/records.json").read_text()) == expected


def test_the_task_fails_when_the_reads_are_not_the_validated_ones(intake):
    intake.write("reads_2.bam", (intake.path / "reads_1.bam"))
    intake.run()
    with pytest.raises(AssertionError, match="The delivered reads are not the ones that were validated"):
        intake.wait()
    assert not (intake.results / "intake").exists()
