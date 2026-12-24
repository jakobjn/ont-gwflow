"""Generate a package from the vendored gwflow template and fit it into this repository.

AGENTS.md lists each departure from the template with its reason. Every edit must match the
template exactly once, so an updated template cannot silently bring a removed part back.
"""

import re
import runpy
import shutil
import tempfile
from pathlib import Path

from workspace import LAYERS, PREFIX, ROOT

TEMPLATE = ROOT / "vendor/gwflow-package-template"
# These files exist once at the repository root, or test and document scripts that do.
SHARED = (".github", ".gitignore", "AGENTS.md", "environment.yml", "scripts", "docs/releasing.md",
          "tests/unit/test_release.py", "tests/unit/test_runtime_image.py")
CHECKOUT = """## Test a checkout

Run `./dev check {name}` from the repository root. It installs this package{image},
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

"""
LOCK = """Write the explicit SHA-256 lock on x86-64 Linux, from the repository root.

```bash
./dev lock packages/tools/{name}/images/runtime/envs/json
```
"""


def new_package(layer, name):
    if not re.fullmatch(PREFIX + r"[a-z0-9]+(-[a-z0-9]+)*", name):
        raise ValueError(f"Use {PREFIX} followed by lowercase words joined with hyphens")
    if existing := next(ROOT.glob(f"packages/*/{name}"), None):
        raise ValueError(f"{existing.relative_to(ROOT)} already exists")
    render = runpy.run_path(TEMPLATE / "new.py")["render"]
    with tempfile.TemporaryDirectory() as temporary:
        package = render(name, Path(temporary), no_image=layer != "tools")
        fit(package, name, image=layer == "tools")
        destination = ROOT / "packages" / layer / name
        shutil.copytree(package, destination)
    return destination


def fit(package, name, *, image):
    for shared in SHARED:
        path = package / shared
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink(missing_ok=not image)

    def edit(path, *replacements):
        text = (package / path).read_text()
        for pattern, replacement in replacements:
            text, count = re.subn(pattern, lambda match: replacement, text, flags=re.M | re.S)
            if count != 1:
                raise RuntimeError(f"The template changed. Expected one match for {pattern!r} in {path}, not {count}")
        (package / path).write_text(text.rstrip("\n") + "\n")

    edit("pyproject.toml",
         (r"gwflow>=1\.1\.0,<2", "gwflow>=1.2.0,<2"),
         (r"^\[project\.urls\]\n[^\n]*\n", ""))
    edit("conda-recipe/meta.yaml",
         (r"gwflow >=1\.1\.0,<2", "gwflow >=1.2.0,<2"),
         (r"^  home: [^\n]*\n", ""))
    edit("tests/unit/test_contract.py",
         (r'"environment\.yml", ', ""),
         (r'"docs/releasing\.md", ', ""),
         (r'^ *"\.github/dependabot\.yml",\n', ""),
         (r"^import re\n", ""),
         (r"\n    def test_workflows\(self\):.*\Z", ""))
    edit("README.md",
         (r"^## Test a checkout\n.*?(?=^## |\Z)",
          CHECKOUT.format(name=name, image=" and builds its image" if image else "")))
    if image:
        edit("README.md", (r"^Generate the explicit SHA-256 lock.*?^```bash\n.*?^```\n", LOCK.format(name=name)))
