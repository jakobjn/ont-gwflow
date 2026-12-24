"""A fresh copy of this repository for the tests of its own commands."""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


class Clone:
    def __init__(self, path):
        """Copy the repository without its packages, and with only the shared part of its tests."""
        self.path = path
        for name in ("dev", "conda-linux-64.lock", "conftest.py", "pytest.ini", "tests/run_directory.py"):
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


@pytest.fixture
def clone(tmp_path):
    """Create a copy with `clone()`, or several with `clone("name")`."""
    return lambda name="clone": Clone(tmp_path / name)
