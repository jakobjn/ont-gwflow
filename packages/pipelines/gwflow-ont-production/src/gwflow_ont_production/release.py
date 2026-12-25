"""Which release runs, and whether it was accepted for clinical use."""

import json
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

from gwflow_ont_clinical_report import Acceptance, Release
from gwflow_ont_science_profile import profile_version


def current_release(bundle):
    return Release(version("gwflow-ont-production"), profile_version(), bundle.release)


def read_acceptance(manifest, release, *, local_images):
    """The acceptance record that the manifest of this release holds, or the reason why there is none.

    Nothing else can take the mark "not validated for clinical use" off a report. The manifest cannot vouch for the images that a site profile
    names, so a run with such images is not the accepted release.
    """
    if manifest is None:
        return "This release has no acceptance record."
    try:
        record = json.loads(Path(manifest).read_text()).get("acceptance")
    except (OSError, ValueError, AttributeError):
        return "The release manifest cannot be read."
    if not isinstance(record, dict):
        return "The release manifest has no acceptance record."
    if record.get("outcome") != "accepted":
        return "The acceptance record does not say that the release was accepted."
    if record.get("release") != asdict(release):
        return f"The acceptance record is for another release than {release.pipeline} with the reference bundle {release.reference_bundle}."
    found = [record.get("record"), record.get("accepted_on")]
    if not all(isinstance(text, str) and text for text in found):
        return "The acceptance record lacks its name or its date."
    if local_images:
        return "The site profile names local images, so these may not be the accepted ones."
    return Acceptance(*found)
