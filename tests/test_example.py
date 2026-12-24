"""The example package, driven with the harness. Copy this pattern into a package's tests/integration."""

from workspace import ROOT

PACKAGE = ROOT / "packages/tools/gwflow-ont-line-count"


def test_reuse_and_recomputation(run_directory, runtime_image):
    run = run_directory(PACKAGE / "example", env={"WORKFLOW_SIF": runtime_image(PACKAGE.name)})
    count = run.results / "summary/count.txt"

    run.run()
    run.wait()
    assert count.read_text() == "2\n"
    first = run.submissions()

    run.run()
    assert run.submissions() == first, "An unchanged run submits nothing"

    run.gwflow("clean", "--delete")
    assert run.plan() == {"summary__example": "reuse"}
    assert count.read_text() == "2\n"

    run.write("profile.toml", "[count]\nminimum_length = 2\n")
    assert run.plan() == {"summary__example": "run"}
    attempt = run.status()["summary__example"]["attempt_id"]
    run.run()
    run.wait()
    assert count.read_text() == "1\n"
    assert run.status()["summary__example"]["attempt_id"] != attempt


def test_planning_needs_no_real_image(run_directory):
    run = run_directory(PACKAGE / "example")
    run.env["WORKFLOW_SIF"] = str(run.placeholder_image())
    assert run.plan() == {"summary__example": "run"}
