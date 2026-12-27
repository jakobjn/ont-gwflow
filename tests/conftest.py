"""Fresh copies of this repository, and small example repositories, for the tests of its own commands."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from example_commands import example_commands

ROOT = Path(__file__).resolve().parents[1]


class Clone:
    def __init__(self, path):
        """Copy the repository without its packages, and with only the shared part of its tests."""
        self.path = path
        for name in ("dev", "conda-linux-64.lock", "conftest.py", "pytest.ini", "tests/run_directory.py", "tests/stand_in.py"):
            (path / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / name, path / name)
        for name in ("scripts", "vendor"):
            shutil.copytree(ROOT / name, path / name)

    def run(self, command, *args):
        # The copy has the locked gwflow, so it needs the default location even if this session uses another one.
        environment = {name: value for name, value in os.environ.items()
                       if not name.startswith("PYTEST_") and name != "ONT_GWFLOW_RUNS"}
        return subprocess.run([self.path / command, *args], cwd="/", env=environment, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

    def dev(self, *args):
        return self.run("dev", *args)


class Repository:
    def __init__(self, path):
        self.path = path
        shutil.copytree(ROOT / "scripts", path / "scripts")

    @classmethod
    def at(cls, path):
        """The repository that another process made there."""
        repository = cls.__new__(cls)
        repository.path = path
        return repository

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

    def git(self, *args):
        settings = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_NOSYSTEM": "1"}
        identity = ["-c", "user.name=Test", "-c", "user.email=test@example.invalid"]
        result = subprocess.run(["git", *identity, *args], cwd=self.path, env=os.environ | settings, text=True,
                                check=True, capture_output=True)
        return result.stdout.strip()

    def commit(self):
        """Commit every file, and return the commit."""
        self.git("add", "--all")
        self.git("commit", "--quiet", "--allow-empty", "--message", "Change")
        return self.git("rev-parse", "HEAD")


@pytest.fixture
def clone(tmp_path):
    """Create a copy with `clone()`, or several with `clone("name")`."""
    return lambda name="clone": Clone(tmp_path / name)


@pytest.fixture
def repository(tmp_path):
    repository = Repository(tmp_path)
    repository.add("types", "gwflow-ont-records")
    repository.add("tools", "gwflow-ont-mapper", requires=["gwflow-ont-records==0.1.0"],
                   source="from gwflow_ont_records import Sample\n")
    return repository


@pytest.fixture(scope="session")
def commands():
    """The commands of the examples of all tool packages, as [template, job, command]."""
    return example_commands()
