"""Find the packages of this repository and check the rules between them."""

import ast
import hashlib
import json
import re
import shlex
import shutil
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
LOCKED_PACKAGE = r"https://conda\.anaconda\.org/[A-Za-z0-9_-]+/(linux-64|noarch)/[^/#?]+#[0-9a-f]{64}"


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
            for node in ast.walk(ast.parse(path.read_text(), str(path))):
                if isinstance(node, ast.Import):
                    modules = [alias.name for alias in node.names]
                elif isinstance(node, ast.ImportFrom) and not node.level:
                    modules = [node.module]
                else:
                    continue
                for module in modules:
                    name = module.partition(".")[0].replace("_", "-")
                    if name.startswith(PREFIX) and name != self.name:
                        yield path, node.lineno, name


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
    rows = [(path.relative_to(root).as_posix(), path.stat().st_mode & 0o100,
             hashlib.sha256(path.read_bytes()).hexdigest()) for path in sorted(paths)]
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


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
    section = []
    for number, line in enumerate(definition.read_text().splitlines(), 1):
        if base := re.match(r"\s*From:(.*)", line, re.I):
            if not re.search(r"@sha256:[0-9a-f]{64}\s*$", base[1]):
                report(definition, "pin the base image with its @sha256: digest", number)
        elif line.startswith("%"):
            section = line.split()
        elif section == ["%files"] and (fields := shlex.split(line, comments=True)):
            source = Path(fields[0])
            if source.is_absolute() or ".." in source.parts:
                report(definition, f"the image can only copy files from images/runtime, not {source}", number)


def check_package(package, known, report):
    pyproject = package.path / "pyproject.toml"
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
            report(package.path / "conda-recipe/meta.yaml", f"pin {name} =={version}")
    for name in pins.keys() - requirements.keys():
        report(package.path / "conda-recipe/meta.yaml", f"{name} is not declared in pyproject.toml")
    for path, line, name in package.imports():
        if problem := crossed(name):
            report(path, problem, line)
        elif name not in requirements:
            report(path, f"{name} is imported but not declared in pyproject.toml", line)
