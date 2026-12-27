"""Connect the Tasks of the production pipeline."""

from dataclasses import fields, replace
from pathlib import Path

from gwflow_ont_annotation import AnnotationParameters, AnnotationReferences, annotation
from gwflow_ont_backbone import BackboneCalls, BackboneParameters, Callsets, PangenomeIndex, backbone
from gwflow_ont_backbone import Reference as MergeReference
from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_gated_calls import CallerParameters, CallReferences, gated_calls
from gwflow_ont_gated_calls import GateParameters as CallGateParameters
from gwflow_ont_inheritance import Person
from gwflow_ont_inheritance import Reference as FamilyReference
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_integration import Evidence, IntegrationParameters, integration
from gwflow_ont_integration import Reference as IntegrationReference
from gwflow_ont_integration import Resources as IntegrationResources
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_longcalld import Reference as LongcalldReference
from gwflow_ont_longphase import Annotation as GeneAnnotation
from gwflow_ont_longphase import HaplotagResources, PhaseParameters, PhaseResources, longphase_haplotag, longphase_phase
from gwflow_ont_longphase import Reference as PhaseReference
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex
from gwflow_ont_read_intake import FilterParameters, read_intake
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import AlignedSample, Callset, ManifestError, SampleReads
from gwflow_ont_science_profile import provisional_parameters, science_parameters
from gwflow_ont_sv_evidence import SvParameters, SvReferences
from gwflow_ont_targeted_modules import ModuleParameters, ModuleReferences, targeted_modules

from .families import Families, FinishedSample, reads_of_parents
from .manifest import accepted_models, caller_model, referral_file
from .review import Reviews, tell_who_is_stopped
from .validate import describe

CALLERS = "deepvariant", "longcalld", "sv", "cnv"  # These stages, and the gate `calls`, are one Composite Task
STAGES = "intake", "align", *CALLERS, "calls", "backbone", "phase", "haplotag", "modules", "integration", "family", "annotation", "review", "report"
CALLSET_FILES = [field.name for field in fields(IntegratedCallset) if field.name != "key"]
ARM = "A3"  # The alignment that the callers use: minimap2, until the benchmark decides


def register_production(workflow, manifest, *, bundle, resources, images=None, reviews, referrals, release_manifest=None):
    """Register the Tasks of every open sample, and of every family whose proband is open.

    `bundle` is the reference bundle. `resources` holds the cores, memory, and walltime of every stage, and `images` names
    local images by stage. For a stage that is a Composite Task, both are keyed by child too. `reviews` is the directory of the
    signed review records. This writes the referral of each sample, and what the run manifest says about its parents, into files in the directory `referrals`. `release_manifest` is the manifest of this release, which names the bundle that it expects, and can hold an acceptance record.
    """
    if resources.keys() != set(STAGES):
        raise ValueError(f"Provide resources for exactly {', '.join(STAGES)}, not {', '.join(resources)}")
    intake_resources = IntakeResources(**resources["intake"])
    images = images or {}
    if unknown := images.keys() - set(STAGES):
        raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
    # A module whose files the bundle lacks does not run. Its result and the report say so.
    module_references = replace(_references(ModuleReferences, bundle), versions={name: file.source["version"] for name, file in bundle.files.items() if file.source})
    module_parameters = ModuleParameters.from_profile(science_parameters("modules"))
    # Before anything reads more of the bundle, because this refuses another one than the release expects.
    reviews = Reviews.prepare(reviews, referrals, manifest, bundle=bundle, release_manifest=release_manifest, resources=resources, images=images)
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

    fasta, fai = bundle.path("fasta"), bundle.path("fai")
    par_regions = bundle.path("par_regions") if "par_regions" in bundle.files else None  # Refused if the reference has chrX or chrY
    call_references = CallReferences(
        deepvariant=CallingReference.from_index(fasta, fai, par_regions),
        longcalld=LongcalldReference(fasta, fai),
        # Every release must have these files. Without a caller, a sample would look as if it had none of its variants.
        sv=SvReferences(fasta, fai, tandem_repeats=bundle.path("tandem_repeats_bed"), graph=bundle.path("minigraph_gfa"), par_regions=par_regions),
        cnv=_references(CnvReferences, bundle),  # The callset names the callers whose files a bundle lacks.
    )
    callers = {sample.key: CallerParameters(
        deepvariant=DeepVariantParameters(caller_model(bundle, "deepvariant", sample), **science_parameters("deepvariant")),
        longcalld=LongcalldParameters(**science_parameters("longcalld")),
        sv=SvParameters.from_profile(science_parameters("sv")),
        cnv=CnvParameters.from_profile(science_parameters("cnv")),
    ) for sample in manifest.open_samples}
    call_limits = CallGateParameters(**science_parameters("calls_gate"), provisional=provisional_parameters("calls_gate"))

    merge_reference = MergeReference(fasta, fai, bundle.path("tandem_repeats_bed"), par_regions)
    # Every release must have the graph. A run without the second look would leave more calls to people, and nobody would know why.
    graph = PangenomeIndex(*(bundle.path(name) for name in ("vg_graph", "vg_distances", "vg_minimizers", "vg_zipcodes")))
    merge_parameters = BackboneParameters.from_profile(science_parameters("backbone"))

    phase_reference, phased_genes = PhaseReference(fasta, fai), GeneAnnotation(bundle.path("genes_gff3"), par_regions)
    phase_parameters = PhaseParameters(**science_parameters("phase"))
    # A place has an answer, and a genotype of a parent counts, from the same quality on that the gate counts as callable.
    min_genotype_quality = science_parameters("calls_gate")["min_callable_genotype_quality"]
    integration_parameters = IntegrationParameters(min_genotype_quality, **science_parameters("integration"))
    integration_resources = IntegrationResources(**resources["integration"])
    families = Families.prepare(
        referrals, reference=FamilyReference(fasta, fai, bundle.path("tandem_repeats_bed"), par_regions), min_genotype_quality=min_genotype_quality,
        parameters=science_parameters("family"), resources=resources["family"], images=images.get("family", {}))
    # A tool whose files the bundle lacks does not run. The ranked result says so, and has the version and the terms of each file.
    annotation_references = replace(_references(AnnotationReferences, bundle), sources={name: file.source for name, file in bundle.files.items() if file.source})
    annotation_parameters = AnnotationParameters.from_profile(science_parameters("annotation"))
    phase_resources, haplotag_resources = PhaseResources(**resources["phase"]), HaplotagResources(**resources["haplotag"])

    results, finished = {}, {}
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
        aligned = workflow.task(
            gated_alignment(
                reads=SampleReads(sample.key, reads), read_metrics=RunMetrics(read_metrics), index=index, references=references,
                alignment=alignment, parameters=limits, resources=resources["align"], images=images.get("align"),
            ),
            alias="align", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}",
        ).outputs
        aligned_sample = AlignedSample(f"{sample.key}.{ARM}", aligned["bam"], aligned["bai"])
        # The second gate. A Task that reads a callset has to take it from here, so that it waits for the gate.
        called = workflow.task(
            gated_calls(
                sample=sample.key, alignment=aligned_sample, karyotype=aligned["karyotype"],
                references=call_references, callers=callers[sample.key], parameters=call_limits,
                resources=_for_calls(resources), images=_for_calls(images),
            ),
            alias="calls", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}",
        ).outputs
        merged = workflow.task(
            backbone(
                sample=sample.key, calls=_all_calls(f"{sample.key}.{ARM}", called), alignment=aligned_sample, karyotype=aligned["karyotype"],
                reference=merge_reference, contigs=call_references.deepvariant.contigs, graph=graph, parameters=merge_parameters,
                resources=resources["backbone"], images=images.get("backbone"),
            ),
            alias="backbone", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/backbone",
        ).outputs
        # The only phase of a sample. Every later Task takes its variants and its reads from these two.
        phased = workflow.task(
            longphase_phase(
                callset=Callset(f"{sample.key}.{ARM}", merged["resolve_vcf"], merged["resolve_tbi"]), alignment=aligned_sample,
                karyotype=aligned["karyotype"], reference=phase_reference, annotation=phased_genes, parameters=phase_parameters,
                resources=phase_resources, image=images.get("phase"),
            ),
            alias="phase", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/phase",
        ).outputs
        phased_callset = Callset(f"{sample.key}.{ARM}", phased["vcf"], phased["tbi"])
        haplotagged = workflow.task(
            longphase_haplotag(
                callset=phased_callset, alignment=aligned_sample, reference=phase_reference,
                resources=haplotag_resources, image=images.get("haplotag"),
            ),
            alias="haplotag", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/haplotag",
        ).outputs
        # Every module has a result here, also one that does not run. A module that crashes stops the integration, and with it the review.
        modules = workflow.task(
            targeted_modules(
                alignment=AlignedSample(f"{sample.key}.{ARM}", haplotagged["bam"], haplotagged["bai"]), untagged_alignment=aligned_sample,
                callset=phased_callset, karyotype=aligned["karyotype"], cnvs=called["cnv_cnvs"],
                contigs=call_references.deepvariant.contigs, references=module_references, parameters=module_parameters,
                resources=resources["modules"], images=images.get("modules"),
            ),
            alias="modules", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/modules",
        ).outputs
        # The last word about the sample. Every later Task takes its variants from here, and no earlier callset.
        integrated = workflow.task(
            integration(
                evidence=Evidence(
                    phased=phased_callset,
                    mosaic=Callset(f"{sample.key}.{ARM}", merged["resolve_mosaic_vcf"], merged["resolve_mosaic_tbi"]),
                    gvcf=called["deepvariant_gvcf"], cnvs=called["cnv_cnvs"], karyotype=aligned["karyotype"],
                    phase_blocks=phased["blocks"], phase_genes=phased["genes"],
                    modules={name.removesuffix("_result"): output for name, output in modules.items() if name.endswith("_result")},
                ),
                reference=IntegrationReference(bundle.path("genes_gff3"), par_regions), parameters=integration_parameters,
                resources=integration_resources, image=images.get("integration"),
            ),
            alias="integration", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/integration",
        ).outputs
        found = {f"align/{name}": output for name, output in aligned.items()} | {_result(name): output for name, output in called.items()}
        for stage, outputs in ("backbone", merged), ("phase", phased), ("haplotag", haplotagged), ("modules", modules), ("integration", integrated):
            found |= {f"{stage}/{name}": output for name, output in outputs.items()}
        results[sample.key] = found
        finished[sample.key] = FinishedSample(
            Person(IntegratedCallset(f"{sample.key}.{ARM}", **{name: integrated[name] for name in CALLSET_FILES}), AlignedSample(f"{sample.key}.{ARM}", haplotagged["bam"], haplotagged["bai"])),
            candidates=called["sv_sniffles2_snf"])

    tell_who_is_stopped(manifest.open_samples, ARM, Path(workflow.working_dir, workflow.results_root))
    samples = {sample.key: sample for sample in manifest.samples}
    compared = {family.proband: families.register(workflow, family, ARM, samples, finished) for family in manifest.families if family.proband in finished}
    parents_of = {family.proband: reads_of_parents(family, finished) for family in manifest.families}
    for sample in manifest.open_samples:
        of_family = compared.get(sample.key, {})
        parents = FamilyResult(f"{sample.key}.{ARM}", **{name: output for name, output in of_family.items() if name != "versions"}) if of_family else None
        ranked = workflow.task(
            annotation(
                callset=finished[sample.key].person.calls, referral=referral_file(referrals, sample), family=parents,
                references=annotation_references, parameters=annotation_parameters, resources=resources["annotation"], images=images.get("annotation"),
            ),
            alias="annotation", key=f"{sample.key}.{ARM}", result_dir=f"{sample.key}/{ARM}/annotation",
        ).outputs
        # The reviewers see all results in here, so those of a new Task belong here too.
        for stage, outputs in ("family", of_family), ("annotation", ranked):
            results[sample.key] |= {f"{stage}/{name}": output for name, output in outputs.items()}
        reviews.register(workflow, sample, ARM, results[sample.key], parents_of.get(sample.key))


def _for_calls(settings):
    """The settings of the callers, and of the checks in `calls`, by child of the Composite Task."""
    return {stage: settings[stage] for stage in CALLERS if stage in settings} | settings.get("calls", {})


def _all_calls(key, called):
    """Every callset in the outputs of `calls`. A variant of a callset that is missing here gets no tier, and nobody can report it."""
    callsets = {"deepvariant": "deepvariant", "longcalld": "longcalld_small", "longcalld_sv": "longcalld_sv", "longcalld_mosaic": "longcalld_mosaic",
                "consensus": "sv_consensus"}
    return BackboneCalls(
        callsets=Callsets(raw_calls=called["sv_consensus_raw_calls"],
                          **{name: Callset(key, called[f"{output}_vcf"], called[f"{output}_tbi"]) for name, output in callsets.items()}),
        cnvs=called["cnv_cnvs"])


def _result(name):
    """The name of a result of `calls` by its stage: sv/consensus_vcf for sv_consensus_vcf, and calls/verdict for verdict."""
    stage, _, output = name.partition("_")
    return f"{stage}/{output}" if stage in CALLERS else f"calls/{name}"


def _references(record, bundle):
    """The files of a bundle that a record names. Those that the bundle lacks are left out, but every bundle needs the genome."""
    return record(**{field.name: bundle.path(field.name) for field in fields(record)
                     if field.name in bundle.files or field.name in ("fasta", "fai")})
