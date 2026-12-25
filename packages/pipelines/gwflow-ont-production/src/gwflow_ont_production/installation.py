"""Identify the code that this Python imports, and compare it with a release manifest.

`./dev release` identifies the code in the environment that it built with the same functions, so both sides always count the same files.
"""

import hashlib
import json
import sys
from functools import cache
from importlib.util import find_spec
from os.path import dirname
from pathlib import Path
from sysconfig import get_path
from traceback import walk_stack

ENGINE = "gwflow", "gwf"  # They decide which jobs run, and a gwflow with a local fix has the same version number.
PROFILE = "science-profile.toml"


def installed_code(packages):
    """The SHA-256 of the code of each package, as this Python would import it."""
    return {package: code_sha256(package_directory(package)) for package in packages}


def installation_problem(manifest):
    """Why this Python does not run the code of a release, or None. The reason names a package, and no path.

    This finds accidents, such as a development copy that hides a package. Whoever can write to the environment can also change this check.
    """
    expected = {name: package["code_sha256"] for name, package in manifest["packages"].items()}
    expected |= {name: manifest["engine"][name]["code_sha256"] for name in ENGINE}
    site_packages = Path(get_path("purelib")).resolve()
    profiles = set()
    for package, checksum in sorted(expected.items()):
        directory = package_directory(package)
        if directory is None:
            return f"The package {package} of the release is not installed."
        if directory.parent != site_packages:
            return elsewhere(package)
        if code_sha256(directory) != checksum:
            return f"The code of the package {package} is not the one in the release manifest."
        profiles |= {file_sha256(path) for path in directory.rglob(PROFILE)}
    if profiles != {profile["sha256"] for profile in manifest["profiles"].values()}:
        return "The science profile is not the one in the release manifest."
    if packages := foreign_packages(site_packages):
        return elsewhere(packages[0])
    if conda_packages() != released_conda_packages(manifest):
        return "The installed packages are not exactly those in the release manifest."
    return None


def elsewhere(package):
    return f"The package {package} is not imported from the environment of the release."


def package_directory(package):
    """The directory that Python imports a package from. The import system knows about editable installations, PYTHONPATH, and what is loaded already."""
    spec = find_spec(package.replace("-", "_"))
    if spec is None or not spec.has_location or not spec.submodule_search_locations:
        return None
    return Path(spec.origin).resolve().parent


def code_sha256(directory):
    """Identify all files of a package, but not the bytecode that Python makes, and not a profile, which has its own checksum in a manifest."""
    files = (path for path in directory.rglob("*") if path.is_file() and path.name != PROFILE)
    rows = [(path.relative_to(directory.parent).as_posix(), file_sha256(path)) for path in sorted(files) if path.parent.name != "__pycache__"]
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def file_sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def foreign_packages(site_packages):
    """The loaded packages that are neither in the environment nor in Python's standard library.

    A module whose own code is running now is the entry file or the command that loaded it, and not a package. It can have several names.
    """
    running = [sys.modules.get(frame.f_globals.get("__name__")) for frame, _ in walk_stack(sys._getframe()) if frame.f_code.co_name == "<module>"]
    standard_library = Path(get_path("stdlib")).resolve()

    @cache
    def is_own(directory):
        directory = Path(directory).resolve()
        if directory.is_relative_to(site_packages):
            return True
        return directory.is_relative_to(standard_library) and "site-packages" not in directory.relative_to(standard_library).parts

    found = set()
    for name, module in list(sys.modules.items()):
        file = getattr(module, "__file__", None)
        if file and module not in running and not is_own(dirname(file)):
            found.add(name.partition(".")[0])
    return sorted(found)


def conda_packages():
    """The SHA-256 of every package that Conda installed here. Whatever pip installed has no record."""
    return {json.loads(path.read_text()).get("sha256") for path in Path(sys.prefix).glob("conda-meta/*.json")}


def released_conda_packages(manifest):
    others = {package["sha256"] for package in manifest["environment"]["packages"].values()}
    return others | {package["conda_sha256"] for package in manifest["packages"].values()}
