"""Build a package's Apptainer image on this machine, once for each content of images/runtime."""

import fcntl
import os
import subprocess
import tempfile
from pathlib import Path

from workspace import tree_digest

CACHE = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache", "ont-gwflow/images")


def runtime_image(package):
    """Return the image of a package directory. All worktrees share the builds. Old ones are safe to delete."""
    context = Path(package) / "images/runtime"
    key = tree_digest(context, [path for path in context.rglob("*") if path.is_file()])
    image = CACHE / f"{Path(package).name}-{key[:16]}.sif"
    CACHE.mkdir(parents=True, exist_ok=True)
    with image.with_suffix(".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not image.exists():
            partial = image.with_suffix(".partial")
            with tempfile.TemporaryDirectory() as empty:
                # Pull public bases without the caller's registry credentials.
                environment = os.environ | {"APPTAINER_CONFIGDIR": empty, "DOCKER_CONFIG": empty}
                subprocess.run(["apptainer", "build", "--force", "--fakeroot", "--disable-cache", partial, "Apptainer.def"],
                               cwd=context, env=environment, check=True, stdout=2)
            partial.rename(image)
    return image
