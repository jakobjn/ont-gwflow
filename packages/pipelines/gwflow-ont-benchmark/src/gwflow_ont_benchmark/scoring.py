"""Score callsets against the truth of their genome, and compare the errors of the callers."""

from dataclasses import dataclass

from gwflow_ont_error_overlap import ErrorTable, SharingParameters, error_overlap
from gwflow_ont_samples import Callset
from gwflow_ont_science_profile import science_parameters
from gwflow_ont_score_small import GenomeReference, PreparedCallset, Scored, SizeLimit, happy_scores, phase_errors, prepared_callset, vcfdist_scores
from gwflow_ont_score_svs import Benchmark, DepthCalls, OverlapParameters, TruvariParameters, VariantCalls, overlap_scores, truvari_scores
from gwflow_ont_score_svs import GenomeReference as SvGenomeReference
from gwflow_ont_scores import TruthSet

STRATUM = "benchmark_stratum_"
SMALL_SCORERS = {"happy": happy_scores, "vcfdist": vcfdist_scores, "phase_errors": phase_errors}
# The callers whose errors are compared, and the scorer that finds them. For the large variants, cuteSV and SVPG run without their limit, because they would
# otherwise share no false call above it.
COMPARED = {
    "small": ("happy", ("deepvariant", "longcalld")),
    "svs": ("truvari", ("sniffles2", "cutesv", "svpg", "longcalld_sv")),
    "large": ("overlap", ("read_depth", "sniffles2", "cutesv_unlimited", "svpg_unlimited", "longcalld_sv")),
}
# The kind of evidence of each caller, as in the merged callset. That of DeepVariant is in the science profile.
ERROR_MODES = dict.fromkeys(("sniffles2", "cutesv", "svpg", "cutesv_unlimited", "svpg_unlimited"), "read_signatures") | {
    "longcalld": "phased_consensus", "longcalld_sv": "phased_consensus", "read_depth": "read_depth"}


@dataclass(frozen=True)
class Stage:
    """A callset of small variants, of large ones, or of both. Only records with one of the FILTER values `filters` are calls.

    `small_scorers` names the scorers of the small variants.
    """

    name: str
    callset: Callset
    small: bool = False
    large: bool = False
    filters: tuple[str, ...] = ("PASS", ".")
    small_scorers: tuple[str, ...] = ("happy", "vcfdist")


@dataclass(frozen=True)
class DepthStage:
    """The copy-number variants of the read depth, merged or of one caller."""

    name: str
    cnvs: object
    caller: str | None = None


def has_large_truth(bundle, genome):
    """Whether there is a truth of the large variants. In the human release, only HG002 has one."""
    return f"benchmark_{genome}_sv_vcf" in bundle.files


class Truths:
    """The truth sets of one genome, which are the same in every arm, and what the scorers need beside the calls."""

    def __init__(self, tasks, bundle, genome):
        self.tasks, self.bundle, self.genome = tasks, bundle, genome
        self.strata = {name.removeprefix(STRATUM): file.path for name, file in bundle.files.items() if name.startswith(STRATUM)}
        if not self.strata:
            raise ValueError(f"The bundle {bundle.release} has no strata. Their names start with {STRATUM}")
        reference = bundle.path("fasta"), bundle.path("fai")
        self.min_sv_length = science_parameters("longcalld")["min_sv_length"]  # Where production splits small and structural variants
        self.small_options = {"reference": GenomeReference(*reference), "parameters": SizeLimit(self.min_sv_length)}
        self.small = self.truth("small")
        self.prepared_small = self.prepared(Callset(genome, self.small.vcf, self.small.tbi), "truth", f"{genome}/truth")
        self.has_large = has_large_truth(bundle, genome)
        if self.has_large:
            self.large_options = {"benchmark": Benchmark(self.truth("sv"), self.strata), "reference": SvGenomeReference(*reference)}

    def truth(self, kind):
        vcf, tbi, regions = (f"benchmark_{self.genome}_{kind}_{file}" for file in ("vcf", "tbi", "bed"))
        return TruthSet(self.genome, self.bundle.files[vcf].source["version"], self.bundle.path(vcf), self.bundle.path(tbi), self.bundle.path(regions))

    def prepared(self, callset, role, result_dir, **options):
        """The small variants of a callset in the form for the scorers."""
        outputs = self.tasks.add("prepare", prepared_callset, callset.key, result_dir, callset=callset, role=role, **options, **self.small_options)
        return PreparedCallset(outputs["vcf"], outputs["tbi"], outputs["counts"])


class Scores:
    """The scores of one genome in one arm. `origin` goes into each of them, so that nobody mixes the scores of different campaigns or settings."""

    def __init__(self, tasks, truths, arm, origin):
        self.tasks, self.truths, self.key, self.directory = tasks, truths, f"{truths.genome}.{arm}", f"{truths.genome}/{arm}"
        self.origin = origin
        self.outputs = {}

    def score(self, stage):
        """Score a callset with every scorer that fits its variants."""
        key = f"{self.key}.{stage.name}"
        if isinstance(stage, DepthStage):
            if self.truths.has_large:
                self.score_overlap(stage.name, DepthCalls(key, stage.cnvs, self.origin, stage.caller))
            return
        if stage.small:
            self.score_small(stage, Callset(key, stage.callset.vcf, stage.callset.tbi))
        if stage.large and self.truths.has_large:
            calls = VariantCalls(key, stage.callset.vcf, self.origin, stage.filters)
            self.add("truvari", truvari_scores, stage.name, calls=calls, parameters=TruvariParameters(self.truths.min_sv_length), **self.truths.large_options)
            self.score_overlap(stage.name, calls)

    def score_small(self, stage, callset):
        calls = self.truths.prepared(callset, "calls", f"{self.directory}/scores/{stage.name}/calls", filters=stage.filters)
        scored = Scored(callset.key, calls, self.truths.small, self.truths.prepared_small, self.origin, self.truths.strata)
        for scorer in stage.small_scorers:
            self.add(scorer, SMALL_SCORERS[scorer], stage.name, scored=scored, **self.truths.small_options)

    def score_overlap(self, name, calls):
        # A variant shorter than one bin cannot show in the read depth.
        shortest = science_parameters("cnv")["cnvpytor"]["bin_size"]
        self.add("overlap", overlap_scores, name, calls=calls, parameters=OverlapParameters(shortest), **self.truths.large_options)

    def add(self, scorer, template, name, **inputs):
        self.outputs[scorer, name] = self.tasks.add(scorer, template, f"{self.key}.{name}", f"{self.directory}/scores/{name}/{scorer}", **inputs)

    def compare_errors(self):
        """Compare the errors of the callers in pairs, to check what the tiers assume about them."""
        profile = science_parameters("backbone")
        modes = ERROR_MODES | {"deepvariant": profile["tiers"]["deepvariant_error_mode"]}
        # Production compares calls with each other up to these distances.
        sv_distance = science_parameters("sv")["consensus"]["max_distance"]
        distances = {"small": profile["merge"]["min_variant_gap"], "svs": sv_distance, "large": sv_distance}
        for group, (scorer, callers) in COMPARED.items():
            if (scorer, callers[0]) not in self.outputs:
                continue  # The genome has no truth of the large variants.
            table = "errors" if scorer == "happy" else "events"
            tables = [ErrorTable(f"{self.key}.{caller}", modes[caller], self.outputs[scorer, caller][table], self.outputs[scorer, caller]["scores"]) for caller in callers]
            self.tasks.add("error_overlap", error_overlap, f"{self.key}.{group}", f"{self.directory}/errors/{group}",
                           tables=tables, parameters=SharingParameters(distances[group]))
