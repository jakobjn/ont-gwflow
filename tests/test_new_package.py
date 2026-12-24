"""`./dev new` and `./dev check`, used from the command line in a fresh copy of this repository."""

import pytest


def test_generated_packages_pass_every_check_unedited(clone):
    copy = clone()
    created = {"types": "gwflow-ont-records", "tools": "gwflow-ont-line-count", "composites": "gwflow-ont-evidence"}
    for layer, name in created.items():
        result = copy.dev("new", layer, name)
        assert result.returncode == 0, result.stdout
        assert (copy.path / "packages" / layer / name / "pyproject.toml").is_file()
    result = copy.dev("check", "--", "-rp", "-n", "2")
    assert result.returncode == 0, result.stdout
    # Each package runs its unit tests and its example on local workers.
    for layer, name in created.items():
        assert f"PASSED packages/{layer}/{name}/tests/integration/run_local.py" in result.stdout
        assert f"PASSED packages/{layer}/{name}/tests/unit/test_task.py" in result.stdout


@pytest.mark.parametrize("arguments, message", [
    (("tools", "gwflow-mapper"), "gwflow-ont-"),
    (("tools", "gwflow-ont-Mapper"), "lowercase"),
    (("extras", "gwflow-ont-mapper"), "invalid choice: 'extras'"),
])
def test_a_misplaced_or_misnamed_package_is_refused(clone, arguments, message):
    copy = clone()
    result = copy.dev("new", *arguments)
    assert result.returncode != 0
    assert message in result.stdout
    assert not (copy.path / "packages").exists()


def test_an_existing_package_is_never_overwritten(clone):
    copy = clone()
    assert copy.dev("new", "types", "gwflow-ont-records").returncode == 0
    readme = copy.path / "packages/types/gwflow-ont-records/README.md"
    readme.write_text("My edits\n")
    result = copy.dev("new", "types", "gwflow-ont-records")
    assert result.returncode != 0 and "already exists" in result.stdout
    # The same name in another layer would give two packages with one identity.
    result = copy.dev("new", "tools", "gwflow-ont-records")
    assert result.returncode != 0 and "already exists" in result.stdout
    assert readme.read_text() == "My edits\n"
