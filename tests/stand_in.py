"""Test a package whose image is too large for every check, with programs that stand in for its tool.

Such a package has `tests/stand_in/stand_in.toml`. It names a package here whose image has what the commands need besides the tool,
and the programs of that directory by their path in the real image.
"""

import tomllib

from image import runtime_image
from workspace import ROOT

# Where the images of this repository have their programs.
PROGRAMS = "/opt/conda/envs/runtime/bin"


def image_and_environment(package):
    """The image for the tests of a package, and what the environment of a run directory needs for it."""
    directory = package / "tests/stand_in"
    if not directory.is_dir():
        return runtime_image(package), {}
    settings = tomllib.loads((directory / "stand_in.toml").read_text())
    binds = ",".join(f"{directory / name}:{path}:ro" for path, name in settings["programs"].items())
    image = runtime_image(ROOT / "packages/tools" / settings["image"])
    return image, {"APPTAINER_BIND": binds, "APPTAINERENV_PREPEND_PATH": PROGRAMS}
