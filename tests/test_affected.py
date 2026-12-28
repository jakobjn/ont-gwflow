"""Which packages CI tests, checked from the command line on small example repositories."""

import json

import pytest

EVERYTHING = {"gwflow-ont-records", "gwflow-ont-mapper", "gwflow-ont-counter", "gwflow-ont-evidence",
              "gwflow-ont-production"}


@pytest.fixture
def history(repository):
    """A committed repository in which production uses evidence, evidence uses mapper, and mapper uses records."""
    repository.add("tools", "gwflow-ont-counter")
    repository.add("composites", "gwflow-ont-evidence", requires=["gwflow-ont-mapper==0.1.0"])
    repository.add("pipelines", "gwflow-ont-production", requires=["gwflow-ont-evidence==0.1.0"])
    (repository.path / ".gitignore").write_text("__pycache__/\n")
    repository.git("init", "--quiet", "--initial-branch", "main")
    repository.commit()
    return repository


def affected(repository, *base):
    result = repository.dev("affected", *base)
    assert result.returncode == 0, result.stderr
    return {row["package"] for row in json.loads(result.stdout)}


def change(repository, *paths):
    """Add a line to each file, commit, and return the commit before that."""
    base = repository.git("rev-parse", "HEAD")
    for path in paths:
        path = repository.path / path
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a") as stream:
            stream.write("# Changed\n")
    repository.commit()
    return base


@pytest.mark.parametrize("path, selected", [
    ("pipelines/gwflow-ont-production/README.md", {"gwflow-ont-production"}),
    ("tools/gwflow-ont-counter/tests/unit/test_new.py", {"gwflow-ont-counter"}),
    ("tools/gwflow-ont-mapper/images/runtime/Apptainer.def",
     {"gwflow-ont-mapper", "gwflow-ont-evidence", "gwflow-ont-production"}),
    ("types/gwflow-ont-records/src/gwflow_ont_records/sample.py", EVERYTHING - {"gwflow-ont-counter"}),
])
def test_a_change_selects_its_package_and_everything_that_depends_on_it(history, path, selected):
    assert affected(history, change(history, f"packages/{path}")) == selected


@pytest.mark.parametrize("path", [
    "conda-linux-64.lock", "scripts/image.py", ".github/workflows/ci.yml", "tests/README.md", "new-directory/file",
    "packages/README.md", "packages/tools/shared.txt", "packages/tools/gwflow-ont-unfinished/README.md",
])
def test_a_path_outside_the_packages_selects_everything(history, path):
    assert affected(history, change(history, path)) == EVERYTHING


def test_only_the_repository_documents_select_nothing(history):
    assert affected(history, change(history, "README.md", "AGENTS.md")) == set()
    assert affected(history, change(history, "README.md", "packages/tools/gwflow-ont-counter/README.md")) == {
        "gwflow-ont-counter"}


def test_a_moved_file_changes_the_package_it_left(history):
    change(history, "packages/tools/gwflow-ont-counter/helper.py")
    base = history.git("rev-parse", "HEAD")
    history.git("mv", "packages/tools/gwflow-ont-counter/helper.py", "packages/pipelines/gwflow-ont-production/")
    history.commit()
    assert affected(history, base) == {"gwflow-ont-counter", "gwflow-ont-production"}


def test_a_removed_package_selects_everything_left(history):
    base = history.git("rev-parse", "HEAD")
    history.git("rm", "-r", "--quiet", "packages/tools/gwflow-ont-counter")
    history.commit()
    assert affected(history, base) == EVERYTHING - {"gwflow-ont-counter"}


def test_changes_that_only_the_base_branch_has_are_ignored(history):
    history.git("switch", "--quiet", "--create", "topic")
    change(history, "packages/tools/gwflow-ont-counter/README.md")
    history.git("switch", "--quiet", "main")
    change(history, "packages/pipelines/gwflow-ont-production/README.md")
    history.git("switch", "--quiet", "topic")
    assert affected(history, "main") == {"gwflow-ont-counter"}
    # CI tests the merge of a pull request, and compares it with its first parent.
    history.git("switch", "--quiet", "main")
    history.git("merge", "--quiet", "--no-ff", "--no-edit", "topic")
    assert affected(history, "HEAD^1") == {"gwflow-ont-counter"}


def test_without_a_base_everything_is_selected(history):
    # CI passes an empty base when the event is not a pull request.
    assert affected(history) == affected(history, "") == EVERYTHING


def test_an_unknown_base_is_an_error_and_not_an_empty_selection(history):
    result = history.dev("affected", "no-such-branch")
    assert result.returncode != 0
    assert "no-such-branch" in result.stderr and "Traceback" not in result.stderr
    assert result.stdout == ""


def test_tests_can_depend_on_an_image_or_a_shared_helper(history):
    helpers = history.path / "tests"
    helpers.mkdir()
    (helpers / "inputs.py").write_text("import shared\n")
    (helpers / "shared.py").write_text("from gwflow_ont_counter.records import Sample\n")
    tests = history.path / "packages/tools/gwflow-ont-mapper/tests"
    tests.mkdir()
    (tests / "test_inputs.py").write_text("from inputs import example\n")
    stand_in = history.path / "packages/pipelines/gwflow-ont-production/tests/stand_in"
    stand_in.mkdir(parents=True)
    (stand_in / "stand_in.toml").write_text('image = "gwflow-ont-counter"\n')
    history.commit()
    assert affected(history, change(history, "packages/tools/gwflow-ont-counter/src/sample.py")) == {
        "gwflow-ont-counter", "gwflow-ont-mapper", "gwflow-ont-production"}
