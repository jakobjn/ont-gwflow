"""Fixtures for the tests in tests/ and in every package, and the runner for package examples."""

import contextlib
import subprocess
import sys

import pytest
from image import runtime_image as build_runtime_image
from run_directory import RunDirectory, environment, supervised, temporary_directory
from stand_in import image_and_environment
from workspace import ROOT


@pytest.fixture
def run_directory():
    """Create run directories with `run_directory(source, files=..., env=...)`. See tests/run_directory.py."""
    with contextlib.ExitStack() as stack:
        yield lambda *args, **options: stack.enter_context(RunDirectory(*args, **options))


@pytest.fixture(scope="session")
def runtime_image():
    """Get the built image of a package with `runtime_image("gwflow-ont-line-count")`."""
    return lambda name: build_runtime_image(next(ROOT.glob(f"packages/tools/{name}")))


@pytest.fixture(scope="session")
def stand_in():
    """Get the image and the `env` for a package that has tests/stand_in. See tests/stand_in.py."""
    return lambda name: image_and_environment(next(ROOT.glob(f"packages/tools/{name}")))


def pytest_collect_file(file_path, parent):
    if file_path.match("packages/*/*/tests/integration/run_local.py"):
        return ExampleFile.from_parent(parent, path=file_path)


class ExampleFile(pytest.File):
    def collect(self):
        yield Example.from_parent(self, name="example")


class Example(pytest.Item):
    """Run the integration script that the gwflow template gives every package."""

    def runtest(self):
        package = self.path.parents[2]
        options, extra = [], {}
        if (package / "images").is_dir():
            image, extra = image_and_environment(package)
            options = ["--image", image]
        # An interrupt, unlike a termination, lets the script stop the workers it started.
        with temporary_directory() as work, supervised([sys.executable, self.path, "--workdir", work / "run", *options],
                                                       orphan_signal="INT", env=environment(**extra)) as script:
            if script.wait(timeout=1200):
                workers = work / "run/workers.log"
                raise AssertionError(f"{self.path} failed\n{workers.read_text() if workers.exists() else ''}")

    def repr_failure(self, excinfo):
        if excinfo.errisinstance((AssertionError, subprocess.SubprocessError)):
            return str(excinfo.value)
        return super().repr_failure(excinfo)

    def reportinfo(self):
        return self.path, None, f"{self.path.relative_to(ROOT)}::example"
