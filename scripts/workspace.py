"""Find the packages of this repository and check the rules between them."""

import ast
import hashlib
import json
import re
import shlex
import shutil
import subprocess
import tomllib
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "gwflow-ont-"
# Which layers each layer may use. Composites nest: gated calls holds the SV and CNV composites.
LAYERS = {
    "types": (),
    "tools": ("types",),
    "composites": ("types", "tools", "composites"),
    "pipelines": ("types", "tools", "composites"),
}
# The first benchmark stage that a changed package affects. AGENTS.md explains them.
STAGES = "B1", "B2", "B3", "B4", "B5", "B6"
LOCKED_PACKAGE = r"https://conda\.anaconda\.org/[A-Za-z0-9_-]+/(linux-64|noarch)/[^/#?]+#[0-9a-f]{64}"
# Finds the file name and the SHA-256 of every package in the text of a lock.
LOCK_LINE = re.compile(r"^https:.*/([^/#]+)#([0-9a-f]{64})$", re.M)


@dataclass(frozen=True)
class Package:
    path: Path

    @property
    def layer(self):
        return self.path.parent.name

    @property
    def name(self):
        return self.path.name

    @cached_property
    def project(self):
        return tomllib.loads((self.path / "pyproject.toml").read_text())["project"]

    @property
    def requirements(self):
        """The declared dependencies on packages of this repository, by name."""
        requirements = map(Requirement, self.project.get("dependencies", ()))
        return {name: str(requirement.specifier) for requirement in requirements
                if (name := canonicalize_name(requirement.name)).startswith(PREFIX)}

    @property
    def recipe_pins(self):
        """The same dependencies as the Conda recipe states them."""
        recipe = (self.path / "conda-recipe/meta.yaml").read_text()
        return dict(re.findall(rf"(?m)^\s*- ({PREFIX}[\w-]+)[ ]*(.*?)\s*$", recipe))

    def imports(self):
        """Yield the file, line, and package of every import from this repository."""
        for path in sorted(self.path.rglob("*.py")):
            for line, module in imported_modules(path):
                name = module.replace("_", "-")
                if name.startswith(PREFIX) and name != self.name:
                    yield path, line, name


def imported_modules(path):
    """Top-level modules imported by a Python source file, with their line numbers."""
    for node in ast.walk(ast.parse(path.read_text(), str(path))):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield node.lineno, alias.name.partition(".")[0]
        elif isinstance(node, ast.ImportFrom) and not node.level:
            yield node.lineno, node.module.partition(".")[0]


def packages(root=ROOT):
    return [Package(path.parent) for path in sorted(root.glob("packages/*/*/pyproject.toml"))]


def source_files(directory):
    """The files below a directory, without the bytecode that Python leaves next to an imported script."""
    return [path for path in directory.rglob("*") if path.is_file() and path.suffix != ".pyc"]


def copy_files(root, paths, destination):
    """Copy files to the same relative paths in another directory."""
    for path in paths:
        copy = destination / path.relative_to(root)
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(path, copy)
    return destination


def tree_digest(root, paths):
    """Identify files by relative path, executable bit, and content."""
    rows = [(path.relative_to(root).as_posix(), path.stat().st_mode & 0o100, sha256(path)) for path in sorted(paths)]
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, **options):
    """Run a command, and return its output. A failure shows the last 20,000 characters, because conda-build writes 6,000 more after the reason."""
    result = subprocess.run(command, text=True, capture_output=True, **options)
    if result.returncode:
        raise ValueError(f"{Path(command[0]).name} {command[1]} failed.\n{(result.stdout + result.stderr)[-20_000:]}")
    return result.stdout


def layout_problems(root=ROOT):
    """Return one line per broken rule. See the layers section of AGENTS.md."""
    problems = []

    def report(path, message, line=None):
        problems.append(f"{path.relative_to(root)}{f':{line}' if line else ''}: {message}")

    for layer in sorted(root.glob("packages/*")):
        if layer.name not in LAYERS:
            report(layer, f"unknown layer, expected one of {', '.join(LAYERS)}")
    known = {package.name: package for package in packages(root) if package.layer in LAYERS}
    for package in known.values():
        check_package(package, known, report)
    for lock in sorted(root.glob("packages/**/*.lock")) + sorted(root.glob("*.lock")):
        for number, line in enumerate(lock.read_text().splitlines(), 1):
            if line and not line.startswith(("#", "@EXPLICIT")) and not re.fullmatch(LOCKED_PACKAGE, line):
                # Never print the line. It can hold an access token.
                report(lock, "expected a public https://conda.anaconda.org URL with a SHA-256. "
                             "Write locks with `./dev lock`", number)
    for definition in sorted(root.glob("packages/*/*/images/runtime/Apptainer.def")):
        check_definition(definition, report)
    return problems


def check_definition(definition, report):
    """An image fingerprint covers images/runtime, so refuse the inputs from elsewhere that could change unnoticed."""
    text = definition.read_text()
    for number, base in base_images(text):
        if not re.search(r"@sha256:[0-9a-f]{64}$", base):
            report(definition, "pin the base image with its @sha256: digest", number)
    for number, fields in copied_files(text):
        source = Path(fields[0])
        if source.is_absolute() or ".." in source.parts:
            report(definition, f"the image can only copy files from images/runtime, not {source}", number)


def base_images(definition):
    """Yield the line number and the name of every base image in the text of a definition."""
    for number, line in enumerate(definition.splitlines(), 1):
        if base := re.match(r"\s*From:(.*)", line, re.I):
            yield number, base[1].strip()


def copied_files(definition):
    """Yield the line number and the fields of every line that copies files from images/runtime into the image."""
    section = []
    for number, line in enumerate(definition.splitlines(), 1):
        if line.startswith("%"):
            section = line.split()
        elif section == ["%files"] and (fields := shlex.split(line, comments=True)):
            yield number, fields


def check_package(package, known, report):
    pyproject = package.path / "pyproject.toml"
    recipe = package.path / "conda-recipe/meta.yaml"
    if package.project["name"] != package.name or not package.name.startswith(PREFIX):
        report(pyproject, f"name the project and its directory alike, starting with {PREFIX}")

    def crossed(name):
        if name not in known:
            return f"{name} is not a package of this repository"
        if known[name].layer not in LAYERS[package.layer]:
            return f"{package.layer} packages must not use {known[name].layer} packages ({name})"
        return None

    requirements = package.requirements
    pins = package.recipe_pins
    for name, specifier in requirements.items():
        if problem := crossed(name):
            report(pyproject, problem)
            continue
        version = known[name].project["version"]
        if specifier != f"=={version}":
            report(pyproject, f"pin {name}=={version}")
        if pins.get(name, "").split(" ")[0] != f"=={version}":
            report(recipe, f"pin {name} =={version}")
    for name in pins.keys() - requirements.keys():
        report(recipe, f"{name} is not declared in pyproject.toml")
    for stage in re.findall(r"^  benchmark-stage:(.*)$", recipe.read_text(), re.M):
        if stage.strip() not in (*STAGES, "none"):
            report(recipe, f"benchmark-stage must be one of {', '.join(STAGES)}, or none")
    for path, line, name in package.imports():
        if problem := crossed(name):
            report(path, problem, line)
        elif name not in requirements:
            report(path, f"{name} is imported but not declared in pyproject.toml", line)
