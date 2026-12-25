"""Build a release on this machine, and write the manifest of what was built. Nothing is published."""

import json
import os
import shutil
import sys
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

from image import fingerprint, image_record, printed_versions, runtime_image
from installed import PROFILE, Installed, check_installation
from workspace import LOCK_LINE, PREFIX, ROOT, layout_problems, packages, run, sha256

PIPELINE = f"{PREFIX}production"


def write_release(directory, bundle):
    """Build every package and image of the current commit into a new directory, and write `release.json` last."""
    directory = Path(directory).absolute()
    if directory.exists():
        raise ValueError(f"{directory} exists already. Name a new directory.")
    commit = committed_source()
    reference = reference_bundle(Path(bundle))
    with (TemporaryDirectory(prefix=f".{directory.name}-", dir=directory.parent) as unfinished,
          TemporaryDirectory() as temporary):
        release, work = Path(unfinished, "release"), Path(temporary)
        source = export(commit, work / "source")
        if problems := layout_problems(source):
            raise ValueError("\n  ".join(["The layout check fails:", *problems]))
        built = packages(source)
        images = {package.name: package for package in built if fingerprint(package.path)}
        progress(f"Checking {len(images)} images")
        files = {name: image_file(package.path, release / f"images/{name}.sif") for name, package in images.items()}
        records = {name: image_record(images[name].path, file) for name, file in files.items()}
        progress(f"Building {len(built)} packages")
        build_channel(source, built, release / "channel", work)
        create_environment(release / "channel", work / "environment", work)
        installed = Installed(work / "environment")
        lock = source / "conda-linux-64.lock"
        if {package["sha256"] for package in installed.others().values()} != {digest for _, digest in LOCK_LINE.findall(lock.read_text())}:
            raise ValueError("The installed environment is not the one in conda-linux-64.lock")
        for name, record in records.items():
            if command := installed.extra(name).get("tool-versions"):
                record["tools"] |= printed_versions(files[name], command)
            if not record["tools"]:
                raise ValueError(f"{name}: nothing states the versions of the tools in its image. Add `tool-versions` to its recipe.")
        manifest = {
            "schema_version": 1,
            "source": {"commit": commit},
            "engine": installed.engine() | {"apptainer": run(["apptainer", "--version"]).split()[-1]},
            "environment": {"lock_sha256": sha256(lock), "packages": installed.others()},
            "packages": installed.packages(),
            "images": records,
            "profiles": installed.profiles(),
            "reference_bundle": reference,
        }
        manifest["release"] = {
            "pipeline": manifest["packages"][PIPELINE]["version"], "science_profile": manifest["profiles"][PROFILE]["version"],
            "reference_bundle": reference["release"],
        }
        (release / "release.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        check_installation(work / "environment", release / "release.json")
        release.rename(directory)
    return directory / "release.json"


def committed_source():
    """The commit that the release is built from. Whatever is not in it would be missing from the release."""
    if changes := git("status", "--porcelain", "--untracked-files=all").splitlines():
        raise ValueError("\n  ".join(["A release is built from a commit, and these files have changes that are not committed:",
                                      *(line[3:] for line in changes)]))
    return git("rev-parse", "HEAD").strip()


def git(*args):
    return run(["git", *args], cwd=ROOT)


def export(commit, directory):
    """The files of a commit. The worktree can also have files that git ignores."""
    archive = directory.with_suffix(".tar")
    git("archive", f"--output={archive}", commit)
    with tarfile.open(archive) as files:
        files.extractall(directory, filter="data")
    return directory


def reference_bundle(manifest):
    """What the manifest of a reference bundle says, after a comparison with its files."""
    try:
        bundle = json.loads(manifest.read_text())
        files = bundle["files"]
        progress(f"Reading {len(files)} files of the reference bundle {bundle['release']}")
        for name, file in files.items():
            if sha256(manifest.resolve().parent / file["path"]) != file["sha256"]:
                raise ValueError(f"the file {name} does not have the checksum in the manifest")
        return {"release": bundle["release"], "basecall_models": bundle["basecall_models"],
                "files": {name: {"sha256": file["sha256"], "version": bundle_version(file)} for name, file in files.items()}}
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise ValueError(f"The reference bundle {manifest} cannot be used: {error}") from error


def bundle_version(file):
    return file["source"]["version"] if "source" in file else f"{file['built_by']['tool']} {file['built_by']['version']}"


def image_file(package, destination):
    """Find or build the image of a package, and keep it in the release, because the shared images can be deleted at any time."""
    image = runtime_image(package).resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    try:
        destination.hardlink_to(image)
    except OSError:  # Another file system
        shutil.copy2(image, destination)
    return destination


def build_channel(source, built, channel, work):
    """Build the packages with the locked ones as the only others, and put all of them in one local channel."""
    channel.mkdir(parents=True)
    run([ROOT / "scripts/download_lock.sh", source / "conda-linux-64.lock", channel])
    conda(work, "index", "--threads", "4", channel)
    conda(work, "build", "--no-anaconda-upload", "--no-test", "--override-channels", "--channel", channel.as_uri(),
          "--croot", work / "build", "--output-folder", work / "built", *(package.path / "conda-recipe" for package in built))
    for file in work.glob("built/noarch/*.conda"):
        shutil.move(file, channel / "noarch")  # The release can be on another file system.
    conda(work, "index", "--threads", "4", channel)


def create_environment(channel, prefix, work):
    """Install every package of a local channel."""
    conda(work, "create", "--yes", "--quiet", "--prefix", prefix, *sorted(channel.glob("*/*.conda")))
    run([prefix / "bin/python", "-Im", "pip", "check"])


def conda(work, *args):
    """Run conda without the network, and without the settings of the user, which can hold a token or switch on an upload."""
    settings = work / "condarc"
    settings.write_text("anaconda_upload: false\nconda_build:\n  pkg_format: 2\n")
    # Its own package cache, because the shared one can hold an earlier build with the same file name. Conda leaves files in TMPDIR.
    # Its own working directory, because conda makes and removes `.empty` there whenever it deletes a directory. If another conda removes it first,
    # the directory stays without a message, and the next build finds no source in it.
    run([os.environ.get("CONDA_EXE", "conda"), *args], cwd=work, env={
        "PATH": os.environ["PATH"], "HOME": str(work), "TMPDIR": str(work), "CONDARC": str(settings), "CONDA_PKGS_DIRS": str(work / "packages"),
        "CONDA_OFFLINE": "true"})


def rebuild(release, prefix):
    """Create the environment of a release at a new prefix, from the packages beside its manifest."""
    if prefix.exists():
        raise ValueError(f"{prefix} exists already. Name a new directory.")
    release = release.absolute()
    manifest = json.loads((release / "release.json").read_text())
    expected = {package["sha256"]: name for name, package in manifest["environment"]["packages"].items()}
    expected |= {package["conda_sha256"]: name for name, package in manifest["packages"].items()}
    found = {sha256(path): path.name for path in release.glob("channel/*/*.conda")}
    if wrong := {(expected | found)[digest] for digest in expected.keys() ^ found.keys()}:
        raise ValueError(f"The channel does not have exactly the packages in the manifest: {', '.join(sorted(wrong))}")
    with TemporaryDirectory() as temporary:
        create_environment(release / "channel", prefix.absolute(), Path(temporary))
    check_installation(prefix, release / "release.json")


def progress(message):
    print(message, file=sys.stderr, flush=True)
