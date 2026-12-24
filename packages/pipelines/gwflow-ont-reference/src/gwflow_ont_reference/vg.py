"""The optional pangenome graph of a release for alignment arm A1, and the Task that indexes it."""

from gwflow_ont_reference_fetch import BundledFile
from gwflow_ont_vg_giraffe import KMER_LENGTH, GraphReference, vg_index

GBZ = "vg_graph"  # The source, by its name in the bundle
BUILT = {"vg_haplotypes"}


def register_vg(gwf, definition, files, *, resources, image=None):
    """Index the graph, and return the new files of the bundle by name. `files` holds those that it already has."""
    parameters = {"kmer_length": KMER_LENGTH}
    key = definition.build_key("gwflow-ont-vg-giraffe", parameters, GBZ, "fasta")
    index = gwf.task(
        vg_index(graph=GraphReference(files[GBZ].file, files["fai"].file), resources=resources, image=image),
        alias="vg", key=key, result_dir=f"vg/{key}",
    )
    built_by = {"tool": "vg", "parameters": parameters, "from": [GBZ, "fai"]}
    return {"vg_haplotypes": BundledFile(index.outputs["haplotype_index"], f"../../vg/{key}/graph.hapl",
                                         built_by=built_by, versions=index.outputs["versions"])}
