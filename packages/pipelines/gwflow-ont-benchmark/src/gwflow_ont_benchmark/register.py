"""Connect the Tasks of the benchmark. Those before the scores are the ones of production, with its science profile, but without its gates."""

from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, deepvariant
from gwflow_ont_deepvariant import Resources as DeepVariantResources
from gwflow_ont_giab_reset import AlignedRun, GenomeRuns, giab_reads
from gwflow_ont_giab_reset import DepthParameters as DownsampleParameters
from gwflow_ont_giab_reset import Reference as SizeReference
from gwflow_ont_giab_reset import Resources as ResetResources
from gwflow_ont_karyotype import KaryotypeParameters, NotMeasured, WindowDepths, karyotype
from gwflow_ont_karyotype import Resources as KaryotypeResources
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_longcalld import Reference as LongcalldReference
from gwflow_ont_longcalld import Resources as LongcalldResources
from gwflow_ont_longcalld import longcalld_call
from gwflow_ont_minimap2 import AlignParameters, AlignResources, ReferenceIndex, minimap2_align
from gwflow_ont_mosdepth import DepthParameters, mosdepth_windows
from gwflow_ont_mosdepth import Resources as DepthResources
from gwflow_ont_read_intake import FilterParameters, PreparedRun, read_intake
from gwflow_ont_read_intake import Resources as IntakeResources
from gwflow_ont_samples import AlignedSample, Callset, SampleReads
from gwflow_ont_science_profile import science_parameters
from gwflow_ont_score_small import GenomeReference, PreparedCallset, Scored, SizeLimit, happy_scores, prepared_callset, vcfdist_scores
from gwflow_ont_score_small import Resources as ScoreResources
from gwflow_ont_scores import TruthSet

from .models import ACCEPTED_MODELS

# The record that holds the resources of each stage.
STAGES = {
    "reset": ResetResources, "intake": IntakeResources, "align": AlignResources, "depth": DepthResources, "karyotype": KaryotypeResources,
    "deepvariant": DeepVariantResources, "longcalld": LongcalldResources, "prepare": ScoreResources, "happy": ScoreResources, "vcfdist": ScoreResources,
}
ARM = "A3"  # Reads aligned with minimap2, as in production
STRATUM = "benchmark_stratum_"


def register_benchmark(workflow, campaign, *, bundle, resources, images=None):
    """Register the Tasks of every genome of a campaign.

    `bundle` is the reference bundle, with the truth sets and strata. `resources` holds the cores, memory, and walltime of every stage, and
    `images` names local images by stage.
    """
    images = images or {}
    if resources.keys() != STAGES.keys():
        raise ValueError(f"Provide resources for exactly {', '.join(STAGES)}, not {', '.join(resources)}")
    if unknown := images.keys() - STAGES.keys():
        raise ValueError(f"There is no stage named {', '.join(sorted(unknown))}")
    options = {stage: {"resources": record(**resources[stage]), "image": images.get(stage)} for stage, record in STAGES.items()}
    benchmark = Benchmark(workflow, bundle, options)
    for genome in campaign.genomes:
        truth, prepared_truth = benchmark.truth(genome.key)
        reads = benchmark.reads(genome, campaign)
        aligned = benchmark.minimap2(reads)
        for callset in benchmark.small_callsets(aligned, genome.models):
            benchmark.score(callset, truth, prepared_truth)


class Benchmark:
    """Adds the Tasks to one workflow. Every method returns what later Tasks read. `options` holds the resources and the image of each stage."""

    def __init__(self, workflow, bundle, options):
        self.workflow, self.bundle, self.options = workflow, bundle, options
        self.fasta, self.fai = bundle.path("fasta"), bundle.path("fai")
        self.par_regions = bundle.path("par_regions") if "par_regions" in bundle.files else None  # Refused if the reference has chrX or chrY
        self.strata = {name.removeprefix(STRATUM): file.path for name, file in bundle.files.items() if name.startswith(STRATUM)}
        if not self.strata:
            raise ValueError(f"The bundle {bundle.release} has no strata. Their names start with {STRATUM}")
        self.scoring = {
            "reference": GenomeReference(self.fasta, self.fai),
            "parameters": SizeLimit(science_parameters("longcalld")["min_sv_length"]),  # Where production splits small and structural variants
        }

    def add(self, stage, template, key, result_dir, **inputs):
        """Add a Task, and return its outputs."""
        return self.workflow.task(template(**inputs, **self.options[stage]), alias=stage, key=key, result_dir=result_dir).outputs

    def truth(self, genome):
        """The truth set of a genome, and its small variants in the form for the scorers."""
        vcf, tbi, regions = (f"benchmark_{genome}_small_{kind}" for kind in ("vcf", "tbi", "bed"))
        callset = Callset(genome, self.bundle.path(vcf), self.bundle.path(tbi))
        truth = TruthSet(genome, self.bundle.files[vcf].source["version"], callset.vcf, callset.tbi, self.bundle.path(regions))
        return truth, self.prepared(callset, "truth", f"{genome}/truth")

    def reads(self, genome, campaign):
        """The reads of a genome at the depth of the campaign, filtered as in production."""
        read_filter = FilterParameters(**science_parameters("intake"))
        unaligned = self.add(
            "reset", giab_reads, genome.key, f"{genome.key}/reset",
            genome=GenomeRuns(genome.key, {run.key: AlignedRun(run.run_id, run.path, run.checksum) for run in genome.runs}),
            reference=SizeReference(self.fasta), parameters=DownsampleParameters(campaign.depth, campaign.seed, read_filter.min_read_quality))
        filtered = {run.key: self.add("intake", read_intake, f"{genome.key}.{run.key}", f"{genome.key}/intake/{run.key}", parameters=read_filter,
                                      run=PreparedRun(run.run_id, *run.models, unaligned[f"reads_{run.key}"]))
                    for run in genome.runs}
        return SampleReads(genome.key, {key: outputs["reads"] for key, outputs in filtered.items()})

    def minimap2(self, reads):
        key = f"{reads.key}.{ARM}"
        index = ReferenceIndex(self.bundle.path("minimap2_index"), self.bundle.files["minimap2_index"].parameters.get("preset"))
        aligned = self.add("align", minimap2_align, key, f"{reads.key}/{ARM}/align",
                           reads=reads, index=index, parameters=AlignParameters(**science_parameters("align")))
        return AlignedSample(key, aligned["bam"], aligned["bai"])

    def small_callsets(self, aligned, models):
        """The small variants of every caller."""
        directory = aligned.key.replace(".", "/")
        from_deepvariant = self.add(
            "deepvariant", deepvariant, aligned.key, f"{directory}/deepvariant",
            alignment=aligned, reference=CallingReference.from_index(self.fasta, self.fai, self.par_regions), karyotype=self.karyotype(aligned),
            parameters=DeepVariantParameters(ACCEPTED_MODELS[models].caller_models["deepvariant"], **science_parameters("deepvariant")))
        from_longcalld = self.add(
            "longcalld", longcalld_call, aligned.key, f"{directory}/longcalld",
            alignment=aligned, reference=LongcalldReference(self.fasta, self.fai), parameters=LongcalldParameters(**science_parameters("longcalld")))
        return [Callset(f"{aligned.key}.deepvariant", from_deepvariant["vcf"], from_deepvariant["tbi"]),
                Callset(f"{aligned.key}.longcalld", from_longcalld["small_vcf"], from_longcalld["small_tbi"])]

    def karyotype(self, aligned):
        """The karyotype that DeepVariant reads, from the same Tasks as in production. Nothing judges it."""
        directory, limits = aligned.key.replace(".", "/"), science_parameters("alignment_gate")
        depths = NotMeasured("The reference bundle has no depth_regions.")
        if "depth_regions" in self.bundle.files:
            depth = self.add("depth", mosdepth_windows, aligned.key, f"{directory}/depth", alignment=aligned,
                             windows=self.bundle.path("depth_regions"), parameters=DepthParameters(limits["min_depth_mapping_quality"]))
            depths = WindowDepths(depth["windows"])
        return self.add("karyotype", karyotype, aligned.key, f"{directory}/karyotype", depths=depths,
                        parameters=KaryotypeParameters(limits["max_copy_deviation"], limits["min_karyotype_depth"], limits["karyotype_bin_size"],
                                                       limits["karyotype_bin_quantile"]))["karyotype"]

    def prepared(self, callset, role, result_dir):
        outputs = self.add("prepare", prepared_callset, callset.key, result_dir, callset=callset, role=role, **self.scoring)
        return PreparedCallset(outputs["vcf"], outputs["tbi"], outputs["counts"])

    def score(self, callset, truth, prepared_truth):
        """Score one callset with both scorers."""
        genome, arm, caller = callset.key.split(".")
        directory = f"{genome}/{arm}/scores/{caller}"
        scored = Scored(callset.key, self.prepared(callset, "calls", f"{directory}/calls"), truth, prepared_truth, self.strata)
        for scorer, template in (("happy", happy_scores), ("vcfdist", vcfdist_scores)):
            self.add(scorer, template, callset.key, f"{directory}/{scorer}", scored=scored, **self.scoring)
