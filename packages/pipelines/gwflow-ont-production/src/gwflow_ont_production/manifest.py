"""Load the manifests that the workflow entry file and `validate` read."""

import json
from pathlib import Path

from gwflow_ont_samples import ManifestError, RunManifest


def load_run(path):
    """Load the normalised manifest that `validate` wrote. gwflow does this on every command, so no reads are opened."""
    manifest = RunManifest.from_json(json.loads(Path(path).read_text()))
    if unread := [sample.run_key(run) for sample in manifest.open_samples for run in sample.runs if run.records is None]:
        raise ManifestError([f"{', '.join(unread)}: not checked yet. Run `gwflow-ont-production validate`"])
    return manifest


def accepted_models(bundle):
    """The pairs of a basecall and a modified-base model that the reference bundle accepts."""
    return {(entry["basecall"], entry["modified"]) for entry in json.loads(Path(bundle).read_text())["basecall_models"]}
