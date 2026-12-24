"""The optional pangenome graph of a release for alignment arm A1, and the Task that indexes it."""

from gwflow_ont_reference_fetch import BundledFile
from gwflow_ont_vg_giraffe import KMER_LENGTH, GraphReference, vg_index

GBZ = "vg_graph"  # The source, by its name in the bundle
# The files that the pipeline makes from it, by their names in the bundle: the output of the Task, and the file name
BUILT = {"vg_haplotypes": ("haplotype_index", "graph.hapl"), "vg_samples": ("samples", "samples.tsv")}


def register_vg(gwf, definition, files, *, prefix, resources, image=None):
    """Index the graph, and return the new files of the bundle by name. `files` holds those that it already has.

    `prefix` comes before the names of the graph and of its index in the bundle.
    """
    gbz = prefix + GBZ
    parameters = {"kmer_length": KMER_LENGTH}
    key = definition.build_key("gwflow-ont-vg-giraffe", parameters, gbz, "fasta")
    index = gwf.task(
        vg_index(graph=GraphReference(files[gbz].file, files["fai"].file), resources=resources, image=image),
        alias="vg", key=key, result_dir=f"vg/{key}",
    )
    built_by = {"tool": "vg", "parameters": parameters, "from": [gbz, "fai"]}
    return {prefix + name: BundledFile(index.outputs[output], f"../../vg/{key}/{filename}",
                                       built_by=built_by, versions=index.outputs["versions"])
            for name, (output, filename) in BUILT.items()}
