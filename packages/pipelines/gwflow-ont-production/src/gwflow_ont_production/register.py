"""Connect the Tasks of the production pipeline."""

from dataclasses import fields

from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex
from gwflow_ont_quality_gate import StatedValues
from gwflow_ont_read_intake import FilterParameters, read_intake
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import ManifestError, SampleReads

from .manifest import accepted_models
from .science import provisional_parameters, science_parameters
from .validate import describe

STAGES = "intake", "align"
ARM = "A3"  # The alignment that the callers use: minimap2, until the benchmark decides


def register_production(workflow, manifest, *, manifest_file, bundle, resources, images=None):
    """Register the Tasks of every open sample.

    `manifest_file` is the file that `manifest` was loaded from, and `bundle` is the reference bundle. `resources` holds the
    cores, memory, and walltime of every stage, and `images` names local images by stage. For a stage that is a Composite
    Task, both are keyed by child too.
    """
    if resources.keys() != set(STAGES):
        raise ValueError(f"Provide resources for exactly {', '.join(STAGES)}, not {', '.join(resources)}")
    intake_resources = IntakeResources(**resources["intake"])
    images = images or {}
    if unknown := images.keys() - set(STAGES):
        raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
    # The site profile can name another bundle than the one that `validate` used.
    accepted = accepted_models(bundle)
    if refused := [f"{sample.run_key(run)}: {describe(run.models)} is not accepted by the bundle {bundle.release}"
                   for sample in manifest.open_samples for run in sample.runs if run.models not in accepted]:
        raise ManifestError(refused)
    read_filter = FilterParameters(**science_parameters("intake"))
    alignment = AlignParameters(**science_parameters("align"))
    limits = GateParameters(**science_parameters("alignment_gate"), provisional=provisional_parameters("alignment_gate"))
    index = ReferenceIndex(bundle.path("minimap2_index"), bundle.files["minimap2_index"].parameters.get("preset"))
    # The checks whose files a bundle lacks are not assessed, and the verdict says so.
    references = GateReferences(**{field.name: bundle.path(field.name) for field in fields(GateReferences)
                                   if field.name in bundle.files or field.name in ("fasta", "fai")})

    for sample in manifest.open_samples:
        reads, read_metrics = {}, {}
        for run in sample.runs:
            intake = workflow.task(
                read_intake(run=run, parameters=read_filter, resources=intake_resources, image=images.get("intake")),
                alias="intake", key=sample.run_key(run), result_dir=f"{sample.key}/intake/{run.key}",
            )
            reads[run.key] = intake.outputs["reads"]
            read_metrics[run.key] = intake.outputs["metrics"]
        # Every later Task takes the outputs of this one, so none runs for a sample that is stopped here.
        workflow.task(
            gated_alignment(
                reads=SampleReads(sample.key, reads), read_metrics=RunMetrics(read_metrics), index=index, references=references,
                genotype=sample.genotype.path if sample.genotype else None,
                stated=StatedValues({"sex": sample.referral.sex}, {"manifest": manifest_file}),
                alignment=alignment, parameters=limits, resources=resources["align"], images=images.get("align"),
            ),
            alias="align", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}",
        )
