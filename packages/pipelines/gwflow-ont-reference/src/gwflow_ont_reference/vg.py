"""The optional pangenome graph of a release for alignment arm A1, and the Task that indexes it."""

from gwflow_ont_reference_fetch import BundledFile
from gwflow_ont_vg_giraffe import KMER_LENGTH, GraphReference, vg_index

GBZ = "vg_graph"  # The source, by its name in the bundle
BUILT = {"vg_haplotypes"}


def register_vg(gwf, definition, files, *, resources, image=None):
    """Index the graph, and return the new files of the bundle by name. `files` holds those that it already has."""
    index = gwf.task(
        vg_index(graph=GraphReference(files[GBZ].file, files["fai"].file), resources=resources, image=image),
        alias="vg", key=definition.release, result_dir=f"vg/{definition.release}",
    )
    built_by = {"tool": "vg", "parameters": {"kmer_length": KMER_LENGTH}, "from": [GBZ, "fai"]}
    return {"vg_haplotypes": BundledFile(index.outputs["haplotype_index"], f"../../vg/{definition.release}/graph.hapl",
                                         built_by=built_by, versions=index.outputs["versions"])}
