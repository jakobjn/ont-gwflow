"""The optional pangenome graph of a release, for alignment arm A1 and for the second look at calls, and the Tasks that index it."""

from gwflow_ont_graph_genotype import CHROMOSOMES, split_graph
from gwflow_ont_reference_fetch import BundledFile
from gwflow_ont_vg_giraffe import KMER_LENGTH, GraphReference, giraffe_index, vg_index

GBZ = "vg_graph"  # The source, by its name in the bundle
# The files that the pipeline makes from it, by their names in the bundle: the output of the Task, and the file name
SAMPLING = {"vg_haplotypes": ("haplotype_index", "graph.hapl"), "vg_samples": ("samples", "samples.tsv")}
MAPPING = {"vg_distances": ("distances", "graph.dist"), "vg_minimizers": ("minimizers", "graph.longread.withzip.min"),
           "vg_zipcodes": ("zipcodes", "graph.longread.zipcodes")}
PARTS = {f"vg_graph_{name}": (name, f"graph.{name}.gbz") for name in CHROMOSOMES}
BUILT = SAMPLING | MAPPING | PARTS


def register_split(gwf, definition, files, *, prefix, resources, image=None):
    """Keep the same graph components for every sample of this release."""
    gbz = prefix + GBZ
    parameters = {"cores": resources.cores}
    key = definition.build_key("gwflow-ont-graph-genotype", parameters, gbz, "fasta")
    parts = gwf.task(split_graph(gbz=files[gbz].file, fai=files["fai"].file, resources=resources, image=image),
                     alias="vg_split", key=key, result_dir=f"vg_split/{key}")
    built_by = {"tool": "vg", "parameters": parameters, "from": [gbz, "fai"]}
    return {prefix + name: BundledFile(parts.outputs[output], f"../../vg_split/{key}/{filename}", built_by=built_by, versions=parts.outputs["versions"])
            for name, (output, filename) in PARTS.items()}


def register_vg(gwf, definition, files, *, prefix, resources, image=None):
    """Index the graph, and return the new files of the bundle by name. `files` holds those that it already has.

    `prefix` comes before the names of the graph and of its indexes in the bundle.
    """
    gbz = prefix + GBZ
    graph = GraphReference(files[gbz].file, files["fai"].file)
    tasks = [("vg", vg_index, {"kmer_length": KMER_LENGTH}, SAMPLING), ("vg_map", giraffe_index, {}, MAPPING)]
    built = {}
    for alias, template, parameters, outputs in tasks:
        key = definition.build_key("gwflow-ont-vg-giraffe", parameters, gbz, "fasta")
        index = gwf.task(template(graph=graph, resources=resources, image=image), alias=alias, key=key, result_dir=f"{alias}/{key}")
        built_by = {"tool": "vg", "parameters": parameters, "from": [gbz, "fai"]}
        built |= {prefix + name: BundledFile(index.outputs[output], f"../../{alias}/{key}/{filename}", built_by=built_by, versions=index.outputs["versions"])
                  for name, (output, filename) in outputs.items()}
    return built
