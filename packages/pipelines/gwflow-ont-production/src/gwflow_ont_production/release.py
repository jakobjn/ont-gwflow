"""Which release runs, with which reference bundle, and whether it was accepted for clinical use."""

import json
import sys
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

from gwflow_ont_clinical_report import Acceptance, Release
from gwflow_ont_reference_bundle import schema_problems
from gwflow_ont_release_manifest import RELEASE_SCHEMA, content_sha256
from gwflow_ont_science_profile import profile_version


def current_release(bundle):
    return Release(version("gwflow-ont-production"), profile_version(), bundle.release)


def expected_release(path, bundle):
    """The release manifest that a site profile names. A run with another reference bundle than the one in it is refused.

    A development checkout has no such manifest, so it can use every bundle, and its reports always have the mark "not validated for clinical use".
    """
    if path is None:
        return None
    manifest = read_release(path)
    expected = manifest["reference_bundle"]
    if expected["release"] != bundle.release:
        raise ValueError(f"The site profile names the reference bundle {bundle.release}, but the release expects {expected['release']}. "
                         f"The release is in {path}.")
    if differences := bundle_differences(expected, bundle):
        raise ValueError(f"The site profile and the release both name the reference bundle {bundle.release}, but these parts differ: "
                         f"{', '.join(differences)}. The release is in {path}.")
    return manifest


def bundle_differences(expected, bundle):
    """The names of the files that differ between two bundles with the same name. The manifest of a bundle has the checksums, so no file is read."""
    released = {(name, file["sha256"]) for name, file in expected["files"].items()}
    found = {(name, file.sha256) for name, file in bundle.files.items()}
    names = sorted({name for name, _ in released ^ found})
    if [asdict(model) for model in bundle.basecall_models] != expected["basecall_models"]:
        names.append("basecall models")
    return names


def read_release(path):
    """Read a release manifest. Without a good one, nobody can say which bundle the release expects."""
    try:
        manifest = json.loads(Path(path).read_text())
        problems = schema_problems(manifest, RELEASE_SCHEMA)
    except (OSError, ValueError, RecursionError) as error:
        problems = [str(error)]
    if problems:
        raise ValueError("\n  ".join([f"The release manifest {path} cannot be used:", *problems]))
    return manifest


def read_acceptance(manifest, release, *, local_images, environment=sys.prefix):
    """The acceptance record in the manifest of this release, or the reason why there is none that counts.

    Nothing else can take the mark "not validated for clinical use" off a report. The record is bound to the content of the manifest, and the manifest
    to the packages that Conda installed in `environment`. Nothing compares the images that a site profile names, so a run with such images is not
    the accepted release.
    """
    if manifest is None:
        return "This release has no acceptance record."
    record = manifest.get("acceptance")
    if not isinstance(record, dict):
        return "The release manifest has no acceptance record."
    if record.get("outcome") != "accepted":
        return "The acceptance record does not say that the release was accepted."
    if record.get("release") != asdict(release):
        return f"The acceptance record is for another release than {release.pipeline} with the reference bundle {release.reference_bundle}."
    if record.get("manifest_sha256") != content_sha256(manifest):
        return "The release manifest changed after the acceptance."
    found = [record.get("record"), record.get("accepted_on")]
    if not all(isinstance(text, str) and text for text in found):
        return "The acceptance record lacks its name or its date."
    if installed_packages(environment) != released_packages(manifest):
        return "The installed packages are not exactly those in the release manifest."
    if local_images:
        return "The site profile names local images, so these may not be the accepted ones."
    return Acceptance(*found)


def installed_packages(environment):
    """The SHA-256 of every package that Conda installed. An editable or pip installation has no record there."""
    return {json.loads(path.read_text()).get("sha256") for path in Path(environment).glob("conda-meta/*.json")}


def released_packages(manifest):
    others = {package["sha256"] for package in manifest["environment"]["packages"].values()}
    return others | {package["conda_sha256"] for package in manifest["packages"].values()}
