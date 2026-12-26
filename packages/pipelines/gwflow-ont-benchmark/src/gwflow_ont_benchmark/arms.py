"""The three alignments that the benchmark compares. Each takes the same reads, and gives an alignment on GRCh38, which the callers read."""

from gwflow_ont_align_minigraph import ArmParameters, SvGraph, align_minigraph
from gwflow_ont_align_vg import IndexedGraph, SamplingParameters, align_vg
from gwflow_ont_minigraph import GraphIndex
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex, minimap2_align
from gwflow_ont_science_profile import science_parameters

PRODUCTION_ARM = "A3"
# The parameters of A1 and A2 are here, and not in the science profile, because production does not use them.
# The authors of the long-read Giraffe tested 16 haplotypes (doi:10.1101/2025.09.29.678807), as `vg haplotypes` samples them without --diploid-sampling.
SAMPLED_HAPLOTYPES = 16
MINIGRAPH = ArmParameters(preset="lr", projection=True)  # Without the projection, the callers would have no alignment.


def vg_inputs(bundle):
    graph = IndexedGraph(bundle.path("loo_vg_graph"), bundle.path("loo_vg_haplotypes"), bundle.path("fai"))
    return {"graph": graph, "parameters": SamplingParameters(num_haplotypes=SAMPLED_HAPLOTYPES)}


def minigraph_inputs(bundle):
    index = GraphIndex(*(bundle.path(f"loo_minigraph_{name}") for name in ("xg", "segments", "contigs")))
    return {"graph": SvGraph(bundle.path("loo_minigraph_gfa"), index, bundle.path("fai")), "parameters": MINIGRAPH}


def minimap2_inputs(bundle):
    index = ReferenceIndex(bundle.path("minimap2_index"), bundle.files["minimap2_index"].parameters.get("preset"))
    return {"index": index, "parameters": AlignParameters(**science_parameters("align"))}


# The stage in the site profile, the Task, and its inputs beside the reads. The graphs of production have HG002 in them, which would give an arm a part of the
# truth, so only those with `loo_` are used.
ARMS = {"A1": ("align_vg", align_vg, vg_inputs), "A2": ("align_minigraph", align_minigraph, minigraph_inputs), "A3": ("align", minimap2_align, minimap2_inputs)}

# What differs between the arms beside the alignment, or fits only one of them.
ARM_LIMITATIONS = [
    "The model of DeepVariant was trained on these genomes, and its documentation does not say on which alignments. If those were of minimap2, this favors A3.",
    "The callers leave out reads below a fixed mapping quality, such as 20 for Sniffles2, cuteSV, and SVPG, and 30 for longcallD. These limits were chosen for minimap2. A mapping "
    "quality of vg or minigraph does not mean the same, so the same limit can leave out more reads, or fewer.",
    "The alignments of vg have no supplementary records. So in A1, the callers of structural variants see a read that is split at a variant only as a read whose end does not match. In "
    "A2, up to 27 bases at each end of a read are not aligned. Unlike minimap2, neither writes the tag NM, which counts the differences of a read.",
    "The second look reads the graph that A1 aligns to, in all arms. So for A1 it is no new evidence, and an error of the graph can count twice. Look at tiers_pass too, which "
    "is the callset before the second look.",
    "The graphs have their own copy of GRCh38. The reference of A3 hides false copies of genes, and nobody checked whether the graphs do too.",
    "The karyotype and the read depth come from the alignment of each arm. So an arm can also differ because its karyotype does.",
    "This comparison does not look at the phase. LongPhase reads the alignment and the methylation of each arm, so the phase can differ too. It is in phase_errors/phase.json of each arm.",
]
