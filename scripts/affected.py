"""Find the packages that a change can break."""

import re
import subprocess

from workspace import ROOT, imported_modules, packages

# No check reads these. Add a path here only if that is true of it.
DOCUMENTS = {"AGENTS.md", "README.md"}


def affected(base):
    """Return the packages changed since `base`, and everything that depends on them.

    A changed path outside the current packages can matter to all of them, so it selects every package.
    So does an empty base.
    """
    known = packages()
    if not base:
        return known
    owners = {package.path.relative_to(ROOT).parts: package.name for package in known}
    selected = {owners.get(tuple(path.split("/")[:3])) for path in changed_paths(base) if path not in DOCUMENTS}
    if None in selected:
        return known
    while dependents := {package.name for package in known if package.requirements.keys() & selected} - selected:
        selected |= dependents
    # A test dependency changes which tests to run, but does not change the package that owns the test.
    return [package for package in known if package.name in selected or test_dependencies(package) & selected]


def test_dependencies(package):
    """Find imports and image names in tests, including their shared helpers and stand-ins."""
    tests = package.path / "tests"
    pending = list(tests.rglob("*.py")) + list(tests.rglob("stand_in.toml"))
    seen, names = set(), set()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        names.update(re.findall(r"\bgwflow-ont-[a-z0-9-]+", path.read_text()))
        if path.suffix == ".py":
            for _, module in imported_modules(path):
                if module.startswith("gwflow_ont_"):
                    names.add(module.replace("_", "-"))
                helper = ROOT / "tests" / f"{module}.py"
                if helper.is_file():
                    pending.append(helper)
    return names


def changed_paths(base):
    """The paths that differ between HEAD and its common ancestor with `base`."""
    # A renamed file changes the package that it left too, so ask for both names.
    result = subprocess.run(["git", "diff", "--name-only", "--no-renames", "-z", "--merge-base", base, "HEAD"],
                            cwd=ROOT, text=True, capture_output=True)
    if result.returncode:
        raise ValueError(result.stderr.strip())
    return result.stdout.split("\0")[:-1]
