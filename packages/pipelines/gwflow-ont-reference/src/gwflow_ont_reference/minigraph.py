"""The optional SV graph of a release: its section in the definition, and the Task that indexes it."""

from gwflow_ont_minigraph import INDEX_FILES, IndexParameters, minigraph_index
from gwflow_ont_reference_fetch import BundledFile

GFA = "minigraph_gfa"  # The source, by its name in the bundle
BUILT = {f"minigraph_{output}": output for output in INDEX_FILES}
SECTION = {
    "type": "object",
    "required": ["contig_prefix"],
    "additionalProperties": False,
    "properties": {"contig_prefix": {"type": "string", "description": "what the graph puts before the names of the contigs"}},
}


def register_minigraph(gwf, definition, files, *, resources, image=None):
    """Index the graph, and return the new files of the bundle by name. `files` holds those that it already has."""
    key = definition.build_key("gwflow-ont-minigraph", definition.minigraph, GFA, "fasta")
    index = gwf.task(
        minigraph_index(gfa=files[GFA].file, fai=files["fai"].file, parameters=IndexParameters(**definition.minigraph),
                        resources=resources, image=image),
        alias="minigraph", key=key, result_dir=f"minigraph/{key}",
    )
    built_by = {"tool": "vg", "parameters": definition.minigraph, "from": [GFA, "fai"]}
    return {name: BundledFile(index.outputs[output], f"../../minigraph/{key}/{INDEX_FILES[output]}",
                              built_by=built_by, versions=index.outputs["versions"])
            for name, output in BUILT.items()}
