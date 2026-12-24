"""Build a package's Apptainer image on this machine, once for each fingerprint of its inputs."""

import fcntl
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

from workspace import copy_files, source_files, tree_digest

CACHE = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache", "ont-gwflow/images")
# The options that can change an image. They are part of its fingerprint.
BUILD_OPTIONS = ["--fakeroot"]


def fingerprint(package):
    """Identify everything that a package's image is built from. A package without an image has no fingerprint."""
    context = Path(package) / "images/runtime"
    if not context.is_dir():
        return None
    inputs = [BUILD_OPTIONS, tree_digest(context, source_files(context))]
    return hashlib.sha256(json.dumps(inputs).encode()).hexdigest()


def runtime_image(package):
    """Return the image of a package directory. All worktrees share the builds. Old ones are safe to delete."""
    package = Path(package)
    key = fingerprint(package)
    if key is None:
        raise ValueError(f"{package.name} has no images/runtime directory")
    image = CACHE / f"{package.name}-{key[:16]}.sif"
    CACHE.mkdir(parents=True, exist_ok=True)
    with image.with_suffix(".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not image.exists():
            build(package / "images/runtime", image)
    return image


def build(context, image):
    partial = image.with_suffix(".partial")
    with tempfile.TemporaryDirectory() as temporary, tempfile.TemporaryDirectory() as empty:
        # Build from a copy, so that the image cannot hold a file that the fingerprint leaves out.
        copy_files(context, source_files(context), Path(temporary))
        # Pull public bases without the caller's registry credentials.
        environment = os.environ | {"APPTAINER_CONFIGDIR": empty, "DOCKER_CONFIG": empty}
        subprocess.run(["apptainer", "build", "--force", "--disable-cache", *BUILD_OPTIONS, partial, "Apptainer.def"],
                       cwd=temporary, env=environment, check=True, stdout=2)
    partial.rename(image)
