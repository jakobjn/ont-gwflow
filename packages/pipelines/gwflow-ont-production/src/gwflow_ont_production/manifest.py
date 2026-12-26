"""Load the manifests that the workflow entry file and `validate` read."""

import json
from pathlib import Path

from gwflow_ont_samples import ManifestError, RunManifest

from . import closed_files


def load_run(path):
    """Load the normalised manifest that `validate` wrote. gwflow does this on every command, so no reads are opened."""
    manifest = RunManifest.from_json(json.loads(Path(path).read_text()))
    if unread := [sample.run_key(run) for sample in manifest.open_samples for run in sample.runs if run.records is None]:
        raise ManifestError([f"{', '.join(unread)}: not checked yet. Run `gwflow-ont-production validate`"])
    return manifest


def referral_file(directory, sample):
    """The file with what the annotation reads of a referral. It is an input of a Task and in no command, because other users can read those.

    It is written only if its content changed, or gwflow would repeat the annotation. So a correction in the run manifest always counts, and no other sample is annotated again.
    """
    path = directory / f"{sample.key}.json"
    document = {"hpo_terms": list(sample.referral.hpo_terms), "gene_panel": sample.referral.gene_panel}
    try:
        current = json.loads(path.read_text())
    except (FileNotFoundError, ValueError):
        current = None
    if current != document:
        directory.mkdir(exist_ok=True)
        closed_files.write(path, document)
    return path


def accepted_models(bundle):
    """The pairs of a basecall and a modified-base model that a reference bundle accepts."""
    return {(model.basecall, model.modified) for model in bundle.basecall_models}


def caller_model(bundle, caller, sample):
    """The model that a reference bundle pairs with the reads of a sample. Another one can give wrong calls, so there is no default."""
    models = sample.runs[0].models  # The schema of the manifest allows only one pair for each sample.
    found, = (model.caller_models for model in bundle.basecall_models if (model.basecall, model.modified) == models)
    if caller not in found:
        raise ManifestError([f"The bundle {bundle.release} names no model of {caller} for {' with '.join(models)}"])
    return found[caller]
