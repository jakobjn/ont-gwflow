"""Connect the Tasks of the production pipeline."""

from dataclasses import fields

from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences, cnv_evidence
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, deepvariant
from gwflow_ont_deepvariant import Resources as DeepVariantResources
from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_longcalld import Reference as LongcalldReference
from gwflow_ont_longcalld import Resources as LongcalldResources
from gwflow_ont_longcalld import longcalld_call
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex
from gwflow_ont_read_intake import FilterParameters, read_intake
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import AlignedSample, Callset, ManifestError, SampleReads
from gwflow_ont_science_profile import provisional_parameters, science_parameters
from gwflow_ont_sv_evidence import SvParameters, SvReferences, sv_evidence

from .manifest import accepted_models, caller_model
from .review import Reviews
from .validate import describe

STAGES = "intake", "align", "deepvariant", "longcalld", "sv", "cnv", "review", "report"
ARM = "A3"  # The alignment that the callers use: minimap2, until the benchmark decides


def register_production(workflow, manifest, *, bundle, resources, images=None, reviews, release_manifest=None):
    """Register the Tasks of every open sample.

    `bundle` is the reference bundle. `resources` holds the cores, memory, and walltime of every stage, and `images` names
    local images by stage. For a stage that is a Composite Task, both are keyed by child too. `reviews` is the directory of the
    signed review records. `release_manifest` is the manifest of this release, which names the bundle that it expects, and can hold an acceptance record.
    """
    if resources.keys() != set(STAGES):
        raise ValueError(f"Provide resources for exactly {', '.join(STAGES)}, not {', '.join(resources)}")
    intake_resources = IntakeResources(**resources["intake"])
    images = images or {}
    if unknown := images.keys() - set(STAGES):
        raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
    # First, because this refuses another bundle than the one that the release expects.
    reviews = Reviews.prepare(reviews, manifest, bundle=bundle, release_manifest=release_manifest, resources=resources, images=images)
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
    references = _references(GateReferences, bundle)

    par_regions = bundle.path("par_regions") if "par_regions" in bundle.files else None  # Refused if the reference has chrX or chrY
    calling_reference = CallingReference.from_index(bundle.path("fasta"), bundle.path("fai"), par_regions)
    deepvariant_parameters = {sample.key: DeepVariantParameters(caller_model(bundle, "deepvariant", sample), **science_parameters("deepvariant"))
                              for sample in manifest.open_samples}
    deepvariant_resources = DeepVariantResources(**resources["deepvariant"])

    longcalld_reference = LongcalldReference(bundle.path("fasta"), bundle.path("fai"))
    longcalld_parameters = LongcalldParameters(**science_parameters("longcalld"))
    longcalld_resources = LongcalldResources(**resources["longcalld"])

    # Every release must have these files. Without a caller, a sample would look as if it had none of its variants.
    sv_references = SvReferences(bundle.path("fasta"), bundle.path("fai"), tandem_repeats=bundle.path("tandem_repeats_bed"),
                                 graph=bundle.path("minigraph_gfa"), par_regions=par_regions)
    sv_parameters = SvParameters.from_profile(science_parameters("sv"))

    cnv_references = _references(CnvReferences, bundle)  # The callset names the callers whose files a bundle lacks.
    cnv_parameters = CnvParameters.from_profile(science_parameters("cnv"))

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
        gated = workflow.task(
            gated_alignment(
                reads=SampleReads(sample.key, reads), read_metrics=RunMetrics(read_metrics), index=index, references=references,
                alignment=alignment, parameters=limits, resources=resources["align"], images=images.get("align"),
            ),
            alias="align", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}",
        )
        tasks = {"align": gated}  # The reviewers see the results of all Tasks in here, so a new caller belongs here too.
        aligned = AlignedSample(f"{sample.key}.{ARM}", gated.outputs["bam"], gated.outputs["bai"])
        tasks["deepvariant"] = workflow.task(
            deepvariant(alignment=aligned, reference=calling_reference, karyotype=gated.outputs["karyotype"],
                        parameters=deepvariant_parameters[sample.key], resources=deepvariant_resources, image=images.get("deepvariant")),
            alias="deepvariant", key=aligned.key, result_dir=f"{sample.key}/{ARM}/deepvariant",
        )
        tasks["longcalld"] = workflow.task(
            longcalld_call(alignment=aligned, reference=longcalld_reference, parameters=longcalld_parameters,
                           resources=longcalld_resources, image=images.get("longcalld")),
            alias="longcalld", key=aligned.key, result_dir=f"{sample.key}/{ARM}/longcalld",
        )
        tasks["sv"] = workflow.task(
            sv_evidence(alignment=aligned, longcalld=Callset(aligned.key, tasks["longcalld"].outputs["sv_vcf"], tasks["longcalld"].outputs["sv_tbi"]),
                        karyotype=gated.outputs["karyotype"], references=sv_references, parameters=sv_parameters,
                        resources=resources["sv"], images=images.get("sv")),
            alias="sv", key=aligned.key, result_dir=f"{sample.key}/{ARM}/sv",
        )
        tasks["cnv"] = workflow.task(
            cnv_evidence(alignment=aligned, karyotype=gated.outputs["karyotype"], references=cnv_references, parameters=cnv_parameters,
                         small_variants=Callset(aligned.key, tasks["deepvariant"].outputs["vcf"], tasks["deepvariant"].outputs["tbi"]),
                         resources=resources["cnv"], images=images.get("cnv")),
            alias="cnv", key=aligned.key, result_dir=f"{sample.key}/{ARM}/cnv",
        )
        reviews.register(workflow, sample, ARM, tasks)


def _references(record, bundle):
    """The files of a bundle that a record names. Those that the bundle lacks are left out, but every bundle needs the genome."""
    return record(**{field.name: bundle.path(field.name) for field in fields(record)
                     if field.name in bundle.files or field.name in ("fasta", "fai")})
