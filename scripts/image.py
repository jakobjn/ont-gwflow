"""Build a package's Apptainer image on this machine, once for each fingerprint of its inputs."""

import fcntl
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

from workspace import LOCK_LINE, base_images, copied_files, copy_files, run, sha256, source_files, tree_digest

CACHE = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache", "ont-gwflow/images")
# The options that can change an image. They are part of its fingerprint.
BUILD_OPTIONS = ["--fakeroot"]
# Prints the record of every Conda package in an image, each followed by a NUL. Some images have no Conda environment.
CONDA_RECORDS = """for file in /opt/conda/envs/*/conda-meta/*.json; do [ ! -e "$file" ] || { cat "$file"; printf '\\000'; }; done"""


def fingerprint(package):
    """Identify everything that a package's image is built from. A package without an image has no fingerprint."""
    context = Path(package) / "images/runtime"
    if not context.is_dir():
        return None
    inputs = [BUILD_OPTIONS, tree_digest(context, source_files(context))]
    return hashlib.sha256(json.dumps(inputs).encode()).hexdigest()


def runtime_image(package):
    """Return the image of a package directory. Packages with equal inputs share one build, which is safe to delete."""
    package = Path(package)
    key = fingerprint(package)
    if key is None:
        raise ValueError(f"{package.name} has no images/runtime directory")
    image = CACHE / f"{key}.sif"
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


def image_record(package, image):
    """What an image holds, after a comparison with the source of its package."""
    context = package / "images/runtime"
    definition = (context / "Apptainer.def").read_text()
    attributes = json.loads(run(["apptainer", "inspect", "--json", "--labels", "--deffile", image]))["data"]["attributes"]
    if attributes["deffile"].strip() != definition.strip():
        raise ValueError(f"The image of {package.name} was built from another definition than its source")
    copies = files_in_image(context, definition)
    if copies and in_image(image, 'sha256sum -- "$@"', *copies) != "".join(f"{sha256(path)}  {copy}\n" for copy, path in copies.items()):
        raise ValueError(f"The image of {package.name} has other files than its source")
    locks = {path.relative_to(context).as_posix(): path for path in source_files(context) if path.suffix == ".lock"}
    # A lock in another directory than envs is for an earlier build stage, and its packages are not in the image.
    final = [path for name, path in locks.items() if name.startswith("envs/") or "/" not in name]
    expected = {name: digest for path in final for name, digest in LOCK_LINE.findall(path.read_text())}
    installed = [json.loads(record) for record in in_image(image, CONDA_RECORDS).split("\0")[:-1]]
    if {record["fn"]: record["sha256"] for record in installed} != expected:
        raise ValueError(f"The image of {package.name} has other packages than its locks")
    named, versions = named_packages(context), {}
    for record in installed:
        if named & {record["name"], record["fn"]}:
            versions.setdefault(record["name"], set()).add(record["version"])
    return {
        "sif_sha256": sha256(image), "fingerprint": fingerprint(package), "bases": [base for _, base in base_images(definition)],
        "apptainer": attributes["labels"]["org.label-schema.usage.apptainer.version"],
        "locks": {name: sha256(path) for name, path in locks.items()},
        # The environments of one image can have different versions of the same tool.
        "tools": {name: ", ".join(sorted(found)) for name, found in versions.items()},
    }


def files_in_image(context, definition):
    """The files that an image has from its source, by their path in the image."""
    found = {}
    for _, (name, copy) in copied_files(definition):
        source = context / name
        if source.is_dir():
            found |= {f"{copy}/{path.relative_to(source)}": path for path in source_files(source)}
        else:
            found[copy] = source
    return found


def named_packages(context):
    """The packages that the source asks for by name. The others are in the image because these need them."""
    names = set()
    for path in context.glob("envs/*/environment.yml"):
        names |= set(re.findall(r"^  - ([\w.-]+)", path.read_text().partition("dependencies:")[2], re.M))
    # A lock beside the environments adds packages without what they need. It has file names.
    for path in context.glob("*.lock"):
        names |= {name for name, _ in LOCK_LINE.findall(path.read_text())}
    return names


def printed_versions(image, command):
    """The versions of tools that no Conda package has. The command prints a line with the name and the version of each."""
    return dict(line.split() for line in in_image(image, command).splitlines())


def in_image(image, script, *args):
    return run(["apptainer", "--quiet", "exec", "--cleanenv", "--contain", image, "bash", "-ec", script, "bash", *args])
