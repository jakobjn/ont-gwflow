"""Keep the installed copies of this worktree's packages current."""

import fcntl
import json
import shutil
import subprocess
import tempfile
from importlib.metadata import version
from pathlib import Path

from workspace import ROOT, packages, tree_digest

ENVIRONMENT = ROOT / ".env"
LOCAL_GWFLOW = ENVIRONMENT / "local-gwflow"


def install():
    """Install new and changed packages, remove deleted ones, and return the names of both."""
    with (ENVIRONMENT / "install.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        record = ENVIRONMENT / "installed.json"
        installed = json.loads(record.read_text()) if record.exists() else {}
        current = {package.name: tree_digest(package.path, build_files(package.path)) for package in packages()}
        changed = [package for package in packages() if installed.get(package.name) != current[package.name]]
        removed = sorted(installed.keys() - current.keys())
        if removed:
            pip("uninstall", "--yes", *removed)
        if changed:
            with tempfile.TemporaryDirectory() as temporary:
                # Building in the source tree would leave build/ behind, and files deleted later with it.
                copies = [copy_build_files(package.path, Path(temporary, package.name)) for package in changed]
                pip("install", "--no-deps", "--no-build-isolation", "--no-index", "--force-reinstall", *copies)
        record.write_text(json.dumps(current, indent=2))
    return [package.name for package in changed], removed


def install_gwflow(source):
    """Install gwflow from a source checkout over the locked version, in this worktree only."""
    source = Path(source).resolve(strict=True)
    with tempfile.TemporaryDirectory() as temporary:
        copy = shutil.copytree(source, Path(temporary, "gwflow"), ignore=shutil.ignore_patterns(".*", "build", "dist"))
        pip("install", "--no-deps", "--no-build-isolation", "--no-index", "--force-reinstall", copy)
    LOCAL_GWFLOW.write_text(f"{source}\n")


def gwflow_origin():
    source = f"installed from {LOCAL_GWFLOW.read_text().strip()}" if LOCAL_GWFLOW.exists() else "from the lock"
    return f"gwflow {version('gwflow')} {source}"


def pip(command, *args):
    subprocess.run([ENVIRONMENT / "bin/python", "-m", "pip", command, "--quiet",
                    "--disable-pip-version-check", *args], check=True)


def build_files(package):
    """The files that end up in a built package. Tests and examples run from the source tree."""
    files = [package / name for name in ("pyproject.toml", "README.md", "LICENSE")]
    return files + [path for path in (package / "src").rglob("*") if path.is_file() and path.suffix != ".pyc"]


def copy_build_files(package, destination):
    for path in build_files(package):
        copy = destination / path.relative_to(package)
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(path, copy)
    return destination
