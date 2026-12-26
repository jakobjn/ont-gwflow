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
