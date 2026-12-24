"""The layer rules, checked from the command line on small example repositories."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


class Repository:
    def __init__(self, path):
        self.path = path
        shutil.copytree(ROOT / "scripts", path / "scripts")

    def add(self, layer, name, *, requires=(), recipe=None, source=""):
        """Add a package. The recipe repeats the requirements unless the test says otherwise."""
        package = self.path / "packages" / layer / name
        module = package / "src" / name.replace("-", "_")
        module.mkdir(parents=True)
        (module / "__init__.py").write_text(source)
        (package / "pyproject.toml").write_text(
            f'[project]\nname = "{name}"\nversion = "0.1.0"\ndependencies = {["gwflow>=1.2.0,<2", *requires]}\n')
        (package / "conda-recipe").mkdir()
        (package / "conda-recipe/meta.yaml").write_text("requirements:\n  run:\n    - gwflow >=1.2.0,<2\n" + "".join(
            f"    - {line}\n" for line in (requires if recipe is None else recipe)))
        return package

    def dev(self, *args):
        return subprocess.run([sys.executable, self.path / "scripts/dev.py", *args], text=True, capture_output=True)


@pytest.fixture
def repository(tmp_path):
    repository = Repository(tmp_path)
    repository.add("types", "gwflow-ont-records")
    repository.add("tools", "gwflow-ont-mapper", requires=["gwflow-ont-records==0.1.0"],
                   source="from gwflow_ont_records import Sample\n")
    return repository


def test_downward_imports_with_exact_pins_pass(repository):
    repository.add("composites", "gwflow-ont-inner", requires=["gwflow-ont-mapper==0.1.0"],
                   recipe=["gwflow-ont-mapper ==0.1.0 py_0"], source="import gwflow_ont_mapper\n")
    # Gated calls holds the SV and CNV composites, so composites may nest.
    repository.add("composites", "gwflow-ont-outer", requires=["gwflow-ont-inner==0.1.0"],
                   source="from gwflow_ont_inner import inner\n")
    repository.add("pipelines", "gwflow-ont-production",
                   requires=["gwflow-ont-outer==0.1.0", "gwflow-ont-records==0.1.0"],
                   source="import gwflow_ont_outer, gwflow_ont_records\n")
    result = repository.dev("layout")
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("layer, imported, message", [
    ("tools", "gwflow_ont_mapper", "tools packages must not use tools packages (gwflow-ont-mapper)"),
    ("types", "gwflow_ont_mapper", "types packages must not use tools packages (gwflow-ont-mapper)"),
    ("types", "gwflow_ont_records", "types packages must not use types packages (gwflow-ont-records)"),
])
def test_import_across_layers_or_tool_packages_is_refused(repository, layer, imported, message):
    package = repository.add(layer, "gwflow-ont-new", source=f"import json\n\ndef late():\n    from {imported}.task import x\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    where = (package / "src/gwflow_ont_new/__init__.py").relative_to(repository.path)
    assert f"{where}:4: {message}" in result.stdout


def test_a_declared_dependency_does_not_excuse_a_crossed_layer(repository):
    repository.add("tools", "gwflow-ont-new", requires=["gwflow-ont-mapper==0.1.0"])
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/pyproject.toml: tools packages must not use tools packages (gwflow-ont-mapper)" in result.stdout


def test_an_undeclared_import_is_refused(repository):
    repository.add("tools", "gwflow-ont-new", source="import gwflow_ont_records\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-records is imported but not declared in pyproject.toml" in result.stdout


@pytest.mark.parametrize("requirement", [
    "gwflow-ont-records", "gwflow-ont-records>=0.1.0", "gwflow-ont-records==0.1.*", "gwflow-ont-records==0.2.0",
    "gwflow_ont_records~=0.1.0",
])
def test_an_internal_dependency_needs_the_exact_version(repository, requirement):
    repository.add("tools", "gwflow-ont-new", requires=[requirement], recipe=["gwflow-ont-records ==0.1.0"])
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/pyproject.toml: pin gwflow-ont-records==0.1.0" in result.stdout


@pytest.mark.parametrize("recipe", [[], ["gwflow-ont-records"], ["gwflow-ont-records >=0.1.0"]])
def test_the_recipe_repeats_the_pin(repository, recipe):
    repository.add("tools", "gwflow-ont-new", requires=["gwflow-ont-records==0.1.0"], recipe=recipe)
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/conda-recipe/meta.yaml: pin gwflow-ont-records ==0.1.0" in result.stdout


def test_a_lock_with_a_channel_token_is_refused(repository):
    lock = repository.path / "packages/tools/gwflow-ont-mapper/images/runtime/envs/runtime/conda-linux-64.lock"
    lock.parent.mkdir(parents=True)
    url = "https://conda.anaconda.org{}/conda-forge/noarch/tool-1-0.conda#" + "a" * 64
    lock.write_text("@EXPLICIT\n" + url.format("") + "\n")
    assert repository.dev("layout").returncode == 0
    lock.write_text("@EXPLICIT\n" + url.format("/t/secret") + "\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "conda-linux-64.lock:2: expected a public https://conda.anaconda.org URL with a SHA-256" in result.stdout
    assert "secret" not in result.stdout


def test_every_problem_is_reported_and_stops_the_check(repository):
    repository.add("tools", "gwflow-ont-one", source="import gwflow_ont_mapper\n")
    repository.add("tools", "gwflow-ont-two", requires=["gwflow-ont-records"])
    repository.add("extras", "gwflow-ont-three")
    result = repository.dev("check")
    assert result.returncode == 1
    for name in ("gwflow-ont-one", "gwflow-ont-two", "packages/extras"):
        assert name in result.stdout
    assert "passed" not in result.stdout
