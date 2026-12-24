"""Connect the Tasks of the production pipeline."""

from gwflow_ont_read_intake import read_intake


def register_production(workflow, manifest, *, image=None):
    """Register the Tasks of every open sample."""
    for sample in manifest.open_samples:
        for run in sample.runs:
            workflow.task(read_intake(run=run, image=image), alias="intake", key=sample.run_key(run),
                          result_dir=f"{sample.key}/intake/{run.key}")
