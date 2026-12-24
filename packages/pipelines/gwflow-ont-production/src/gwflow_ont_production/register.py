"""Connect the Tasks of the production pipeline."""

from gwflow_ont_minimap2 import AlignParameters, AlignResources, ReferenceIndex, minimap2_align
from gwflow_ont_read_intake import FilterParameters, read_intake
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_samples import ManifestError, SampleReads

from .manifest import accepted_models
from .science import science_parameters
from .validate import describe

STAGES = {"intake": IntakeResources, "align": AlignResources}
ARM = "A3"  # The alignment that the callers use: minimap2, until the benchmark decides


def register_production(workflow, manifest, *, bundle, resources, images=None):
    """Register the Tasks of every open sample.

    `bundle` is the reference bundle. `resources` holds the cores, memory, and walltime of every stage, and `images`
    names local images by stage.
    """
    if resources.keys() != STAGES.keys():
        raise ValueError(f"Provide resources for exactly {', '.join(STAGES)}, not {', '.join(resources)}")
    resources = {stage: STAGES[stage](**options) for stage, options in resources.items()}
    images = images or {}
    if unknown := images.keys() - STAGES.keys():
        raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
    # The site profile can name another bundle than the one that `validate` used.
    accepted = accepted_models(bundle)
    if refused := [f"{sample.run_key(run)}: {describe(run.models)} is not accepted by the bundle {bundle.release}"
                   for sample in manifest.open_samples for run in sample.runs if run.models not in accepted]:
        raise ManifestError(refused)
    read_filter = FilterParameters(**science_parameters("intake"))
    alignment = AlignParameters(**science_parameters("align"))
    index = ReferenceIndex(bundle.path("minimap2_index"), bundle.files["minimap2_index"].parameters.get("preset"))

    for sample in manifest.open_samples:
        reads = {}
        for run in sample.runs:
            intake = workflow.task(
                read_intake(run=run, parameters=read_filter, resources=resources["intake"], image=images.get("intake")),
                alias="intake", key=sample.run_key(run), result_dir=f"{sample.key}/intake/{run.key}",
            )
            reads[run.key] = intake.outputs["reads"]
        workflow.task(
            minimap2_align(reads=SampleReads(sample.key, reads), index=index, parameters=alignment,
                           resources=resources["align"], image=images.get("align")),
            alias="align", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/align",
        )
