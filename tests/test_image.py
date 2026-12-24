"""Image fingerprints and builds, checked from the command line on small example repositories."""

import json
import os
import py_compile
import shutil
from pathlib import Path

import pytest

DEFINITION = f"Bootstrap: docker\nFrom: example/base@sha256:{'a' * 64}\n\n%files\n    envs /opt/envs\n    tool.py /opt/\n"


@pytest.fixture
def context(repository):
    """The image inputs of the mapper package."""
    context = repository.path / "packages/tools/gwflow-ont-mapper/images/runtime"
    (context / "envs/runtime").mkdir(parents=True)
    (context / "Apptainer.def").write_text(DEFINITION)
    (context / "envs/runtime/conda-linux-64.lock").write_text("@EXPLICIT\n")
    (context / "tool.py").write_text("print('mapped')\n")
    return context


def fingerprints(repository):
    result = repository.dev("affected")
    assert result.returncode == 0, result.stderr
    return {row["package"]: row["image"] for row in json.loads(result.stdout)}


def test_only_a_package_with_an_image_has_a_fingerprint(repository, context):
    found = fingerprints(repository)
    assert found["gwflow-ont-records"] is None
    assert len(found["gwflow-ont-mapper"]) == 64


def edit_definition(context):
    (context / "Apptainer.def").write_text(DEFINITION + "\n%post\n    true\n")


def edit_lock(context):
    (context / "envs/runtime/conda-linux-64.lock").write_text("@EXPLICIT\n# another package\n")


def add_file(context):
    (context / "envs/runtime/environment.yml").touch()


def rename_file(context):
    (context / "tool.py").rename(context / "renamed.py")


def make_executable(context):
    (context / "tool.py").chmod(0o755)


@pytest.mark.parametrize("edit", [edit_definition, edit_lock, add_file, rename_file, make_executable])
def test_a_changed_image_input_changes_the_fingerprint(repository, context, edit):
    before = fingerprints(repository)
    edit(context)
    assert fingerprints(repository)["gwflow-ont-mapper"] != before["gwflow-ont-mapper"]


def edit_the_package(repository, context):
    package = context.parents[1]
    (package / "src/gwflow_ont_mapper/task.py").write_text("NEW = True\n")
    (package / "README.md").write_text("New\n")
    project = package / "pyproject.toml"
    project.write_text(project.read_text().replace('version = "0.1.0"', 'version = "0.2.0"'))


def edit_another_image(repository, context):
    other = repository.add("tools", "gwflow-ont-counter") / "images/runtime"
    other.mkdir(parents=True)
    (other / "Apptainer.def").write_text(DEFINITION)


def check_out_again(repository, context):
    # Git records neither times nor the permissions that the umask decides.
    for path in context.rglob("*.*"):
        path.chmod(0o600)
        os.utime(path, (0, 0))


def import_an_image_script(repository, context):
    # A unit test that imports the script leaves this behind.
    py_compile.compile(context / "tool.py")


@pytest.mark.parametrize("edit", [edit_the_package, edit_another_image, check_out_again, import_an_image_script])
def test_anything_else_keeps_the_fingerprint(repository, context, edit):
    before = fingerprints(repository)
    edit(repository, context)
    assert fingerprints(repository)["gwflow-ont-mapper"] == before["gwflow-ont-mapper"]


@pytest.fixture
def builds(tmp_path, monkeypatch):
    """Put a stand-in for Apptainer first in the PATH. Its image is the list of files that the build could read."""
    (tmp_path / "bin").mkdir()
    apptainer = tmp_path / "bin/apptainer"
    apptainer.write_text('#!/bin/sh\necho build >> "$BUILDS"\nfor last; do image=$definition definition=$last; done\n'
                         'find . -type f | sort > "$image"\n')
    apptainer.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    monkeypatch.setenv("BUILDS", str(tmp_path / "builds"))
    return tmp_path / "builds"


def test_an_image_is_built_once_for_each_fingerprint_from_exactly_its_inputs(repository, context, builds):
    def build(package="gwflow-ont-mapper"):
        result = repository.dev("image", package)
        assert result.returncode == 0, result.stderr
        return Path(result.stdout.strip())

    import_an_image_script(repository, context)
    image = build()
    assert image.read_text().split() == ["./Apptainer.def", "./envs/runtime/conda-linux-64.lock", "./tool.py"]
    assert fingerprints(repository)["gwflow-ont-mapper"] == image.stem
    edit_the_package(repository, context)
    assert build() == image
    shutil.copytree(context, repository.add("tools", "gwflow-ont-counter") / "images/runtime")
    assert build("gwflow-ont-counter") == image
    assert builds.read_text().count("build") == 1
    edit_definition(context)
    assert build() != image
    assert builds.read_text().count("build") == 2
