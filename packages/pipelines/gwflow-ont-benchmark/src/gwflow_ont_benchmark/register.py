"""Connect the Tasks of the benchmark. Those before the scores are the ones of production, with its science profile, but without its gates."""

from dataclasses import replace
from functools import cached_property
from importlib.metadata import version

from gwflow_ont_backbone import BackboneCalls, BackboneParameters, Callsets, PangenomeIndex, backbone
from gwflow_ont_backbone import Reference as MergeReference
from gwflow_ont_call_qc import CountParameters, SampleCalls, count_calls
from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences, cnv_evidence
from gwflow_ont_cutesv import Reference as CutesvReference
from gwflow_ont_cutesv import cutesv_call
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, deepvariant
from gwflow_ont_giab_reset import AlignedRun, GenomeRuns, UnalignedRun, giab_reads
from gwflow_ont_giab_reset import DepthParameters as DownsampleParameters
from gwflow_ont_giab_reset import Reference as SizeReference
from gwflow_ont_karyotype import KaryotypeParameters, NotMeasured, WindowDepths, karyotype
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_longcalld import Reference as LongcalldReference
from gwflow_ont_longcalld import longcalld_call
from gwflow_ont_longphase import Annotation, PhaseParameters, longphase_phase
from gwflow_ont_longphase import Reference as PhaseReference
from gwflow_ont_mosdepth import DepthParameters, mosdepth_windows
from gwflow_ont_read_intake import FilterParameters, PreparedRun, read_intake
from gwflow_ont_samples import AlignedSample, Callset, SampleReads
from gwflow_ont_science_profile import profile_sha256, science_parameters
from gwflow_ont_scores import Origin, SequencedRun
from gwflow_ont_sv_evidence import SvParameters, SvReferences, sv_evidence
from gwflow_ont_svpg import Reference as SvpgReference
from gwflow_ont_svpg import svpg_call

from .arms import ARMS
from .models import ACCEPTED_MODELS
from .scoring import DepthStage, Scores, Stage, Truths
from .tasks import Tasks

NO_LIMIT = 1_000_000_000  # Longer than any chromosome


def register_benchmark(workflow, campaign, *, bundle, resources, images=None):
    """Register the Tasks of every genome of a campaign, in each of its alignment arms.

    `bundle` is the reference bundle, with the truth sets and strata. `resources` holds the cores, memory, and walltime of every stage, and
    `images` names local images by stage. For a stage that is a Composite Task, both are keyed by child too.
    """
    tasks = Tasks(workflow, resources, images or {})
    for genome in campaign.genomes:
        reads, truths = campaign_reads(tasks, bundle, genome, campaign), Truths(tasks, bundle, genome.key)
        origin = Origin(campaign.depth, campaign.seed, [SequencedRun(run.run_id, *run.models) for run in genome.runs], version("gwflow-ont-benchmark"), profile_sha256(), campaign.sha256)
        for arm in campaign.arms:
            scores = Scores(tasks, truths, arm, origin)
            calls = Calls(tasks, bundle, genome, reads, arm)
            calls.count()
            for stage in calls.stages:
                scores.score(stage)
            if truths.has_large:
                for stage in calls.unlimited_stages:
                    scores.score(stage)
            scores.compare_errors()


def campaign_reads(tasks, bundle, genome, campaign):
    """The reads of a genome at the depth of the campaign, filtered as in production. All arms get the same files."""
    key = genome.key
    read_filter = FilterParameters(**science_parameters("intake"))
    runs = {}
    for run in genome.runs:
        if run.delivery:  # As in production, the Task fails if the files are not those that `validate` saw.
            delivered = tasks.add("intake", read_intake, f"{key}.{run.key}", f"{key}/delivery/{run.key}", alias="delivery", parameters=read_filter, run=run.delivery)
            runs[run.key] = UnalignedRun(delivered["reads"])
        else:
            runs[run.key] = AlignedRun(run.run_id, run.path, run.checksum)
    unaligned = tasks.add(
        "reset", giab_reads, key, f"{key}/reset",
        genome=GenomeRuns(key, runs),
        reference=SizeReference(bundle.path("fasta")), parameters=DownsampleParameters(campaign.depth, campaign.seed, read_filter.min_read_quality))
    filtered = {run.key: tasks.add("intake", read_intake, f"{key}.{run.key}", f"{key}/intake/{run.key}", parameters=read_filter,
                                   run=PreparedRun(run.run_id, *run.models, unaligned[f"reads_{run.key}"]))
                for run in genome.runs}
    return SampleReads(key, {run: outputs["reads"] for run, outputs in filtered.items()})


class Calls:
    """The callsets of one genome in one arm, from the Tasks of production. A Task is added when something reads its outputs.

    Only the alignment depends on the arm. Whatever else does would make the comparison of the arms unfair.
    """

    def __init__(self, tasks, bundle, genome, reads, arm):
        self.tasks, self.bundle, self.genome, self.reads, self.arm = tasks, bundle, genome, reads, arm
        self.key, self.directory = f"{genome.key}.{arm}", f"{genome.key}/{arm}"
        self.fasta, self.fai = bundle.path("fasta"), bundle.path("fai")
        self.par_regions = self.optional("par_regions")  # Refused if the reference has chrX or chrY

    def optional(self, name):
        return self.bundle.path(name) if name in self.bundle.files else None

    def add(self, stage, template, **inputs):
        """Add a Task for the aligned genome."""
        return self.tasks.add(stage, template, self.key, f"{self.directory}/{stage}", **inputs)

    def callset(self, outputs, name=""):
        return Callset(self.key, outputs[f"{name}vcf"], outputs[f"{name}tbi"])

    @property
    def stages(self):
        """Every callset that is scored. Another one needs only another line here."""
        merged, tiers, resolved = (self.callset(self.backbone, name) for name in ("merge_", "tiers_", "resolve_"))
        return [
            Stage("deepvariant", self.callset(self.deepvariant), small=True),
            Stage("longcalld", self.callset(self.longcalld, "small_"), small=True),
            Stage("longcalld_sv", self.callset(self.longcalld, "sv_"), large=True),
            *(Stage(name, self.callset(self.sv, f"{name}_"), large=True) for name in ("sniffles2", "cutesv", "svpg", "consensus")),
            Stage("merge", merged, small=True, large=True),
            Stage("tiers_pass", tiers, small=True, large=True, filters=("PASS",)),
            Stage("tiers_check", tiers, small=True, large=True, filters=("check",)),
            Stage("resolve_pass", resolved, small=True, large=True, filters=("PASS",)),
            Stage("resolve_check", resolved, small=True, large=True, filters=("check",)),
            # The variants of `resolve_pass`, so only what depends on their phase is new.
            Stage("phased", self.callset(self.phase), small=True, filters=("PASS",), small_scorers=("vcfdist", "phase_errors")),
            DepthStage("read_depth", self.cnv["cnvs"]),
            *(DepthStage(caller, self.cnv["cnvs"], caller) for caller in ("qdnaseq", "cnvpytor", "spectre") if f"{caller}_calls" in self.cnv),
        ]

    @property
    def unlimited_stages(self):
        """cuteSV and SVPG once more, without the limit on the length that they have in production."""
        cutesv = self.add("cutesv_unlimited", cutesv_call, alignment=self.aligned, reference=CutesvReference(self.fasta, self.fai),
                          parameters=replace(self.sv_parameters.cutesv, max_sv_length=NO_LIMIT))
        svpg = self.add("svpg_unlimited", svpg_call, alignment=self.aligned, reference=SvpgReference(self.fasta, self.fai, self.sv_references.graph),
                        parameters=replace(self.sv_parameters.svpg, max_sv_length=NO_LIMIT))
        return [Stage("cutesv_unlimited", self.callset(cutesv), large=True), Stage("svpg_unlimited", self.callset(svpg), large=True)]

    @cached_property
    def aligned(self):
        stage, template, inputs = ARMS[self.arm]
        outputs = self.tasks.add(stage, template, self.key, f"{self.directory}/align", alias="align", reads=self.reads, **inputs(self.bundle))
        return AlignedSample(self.key, outputs["bam"], outputs["bai"])

    @cached_property
    def karyotype(self):
        """The karyotype that the callers read, from the same Tasks as in production. Nothing judges it."""
        limits, windows = science_parameters("alignment_gate"), self.optional("depth_regions")
        if windows:
            depth = self.add("depth", mosdepth_windows, alignment=self.aligned, windows=windows, parameters=DepthParameters(limits["min_depth_mapping_quality"]))
            depths = WindowDepths(depth["windows"])
        else:
            depths = NotMeasured("The reference bundle has no depth_regions.")
        parameters = KaryotypeParameters(limits["max_copy_deviation"], limits["min_karyotype_depth"], limits["karyotype_bin_size"], limits["karyotype_bin_quantile"])
        return self.add("karyotype", karyotype, depths=depths, parameters=parameters)["karyotype"]

    @cached_property
    def calling_reference(self):
        return CallingReference.from_index(self.fasta, self.fai, self.par_regions)

    @cached_property
    def deepvariant(self):
        model = ACCEPTED_MODELS[self.genome.models].caller_models["deepvariant"]
        return self.add("deepvariant", deepvariant, alignment=self.aligned, reference=self.calling_reference,
                        karyotype=self.karyotype, parameters=DeepVariantParameters(model, **science_parameters("deepvariant")))

    @cached_property
    def longcalld(self):
        return self.add("longcalld", longcalld_call, alignment=self.aligned, reference=LongcalldReference(self.fasta, self.fai),
                        parameters=LongcalldParameters(**science_parameters("longcalld")))

    @cached_property
    def sv_parameters(self):
        return SvParameters.from_profile(science_parameters("sv"))

    @cached_property
    def sv_references(self):
        # SVPG reads the alleles of the graph. The graph of production holds HG002, so it would give SVPG a part of the truth.
        return SvReferences(self.fasta, self.fai, tandem_repeats=self.bundle.path("tandem_repeats_bed"), graph=self.bundle.path("loo_minigraph_gfa"),
                            par_regions=self.par_regions)

    @cached_property
    def sv(self):
        return self.add("sv", sv_evidence, alignment=self.aligned, longcalld=self.callset(self.longcalld, "sv_"), karyotype=self.karyotype,
                        references=self.sv_references, parameters=self.sv_parameters)

    @cached_property
    def cnv(self):
        # Only Spectre reads the small variants, if the science profile switches it on.
        return self.add("cnv", cnv_evidence, alignment=self.aligned, karyotype=self.karyotype, small_variants=self.callset(self.deepvariant), parameters=CnvParameters.from_profile(science_parameters("cnv")),
                        references=CnvReferences(self.fasta, self.fai, self.optional("qdnaseq_bins"), self.par_regions))

    @cached_property
    def backbone(self):
        callsets = Callsets(
            deepvariant=self.callset(self.deepvariant), longcalld=self.callset(self.longcalld, "small_"), longcalld_sv=self.callset(self.longcalld, "sv_"),
            longcalld_mosaic=self.callset(self.longcalld, "mosaic_"), consensus=self.callset(self.sv, "consensus_"), raw_calls=self.sv["consensus_raw_calls"])
        # The second look asks a pangenome graph which variants are real. In the graph of production, HG002 itself would answer.
        graph = PangenomeIndex(*(self.bundle.path(f"loo_vg_{name}") for name in ("graph", "distances", "minimizers", "zipcodes")))
        return self.add("backbone", backbone, sample=self.genome.key, calls=BackboneCalls(callsets, self.cnv["cnvs"]), alignment=self.aligned,
                        karyotype=self.karyotype, graph=graph, contigs=self.calling_reference.contigs,
                        reference=MergeReference(self.fasta, self.fai, self.bundle.path("tandem_repeats_bed"), self.par_regions),
                        parameters=BackboneParameters.from_profile(science_parameters("backbone")))

    @cached_property
    def phase(self):
        return self.add("phase", longphase_phase, callset=self.callset(self.backbone, "resolve_"), alignment=self.aligned, karyotype=self.karyotype,
                        reference=PhaseReference(self.fasta, self.fai), annotation=Annotation(self.bundle.path("genes_gff3"), self.par_regions),
                        parameters=PhaseParameters(**science_parameters("phase")))

    def count(self):
        """The numbers that the second gate of production judges, such as the heterozygosity of chrX. Here, nothing judges them."""
        limits = science_parameters("calls_gate")
        calls = SampleCalls(deepvariant_vcf=self.deepvariant["vcf"], deepvariant_gvcf=self.deepvariant["gvcf"], longcalld_small_vcf=self.longcalld["small_vcf"],
                            longcalld_mosaic_vcf=self.longcalld["mosaic_vcf"], sv_vcf=self.sv["consensus_vcf"], cnvs=self.cnv["cnvs"])
        self.add("counts", count_calls, calls=calls, karyotype=self.karyotype, fai=self.fai, par_regions=self.par_regions,
                 parameters=CountParameters(limits["min_callable_genotype_quality"], limits["min_snvs_for_ratios"]))
