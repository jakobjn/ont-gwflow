"""The optional table of related symptoms, and the Task that makes it for SvAnna. It depends on no sample, so production never makes it."""

from gwflow_ont_reference_fetch import BundledFile
from gwflow_ont_svanna import Ontology, term_similarity

# The sources, by their names in the bundle. Without the diseases of the genes, the others are only fetched.
DISEASE_GENES = "mim2gene"
SOURCES = {"terms": "hpo_json", "diseases": "hpo_annotations", "disease_genes": DISEASE_GENES, "gene_names": "gene_names"}
BUILT = "svanna_similarity"


def problems(sources):
    """What the sources of a definition lack for the table."""
    missing = [name for name in SOURCES.values() if name not in sources]
    if DISEASE_GENES in sources and missing:
        return [f"sources.{DISEASE_GENES}: needs the sources {' and '.join(missing)} too"]
    return []


def register_similarity(gwf, definition, files, *, resources, image=None):
    """Make the table, and return it as a file of the bundle."""
    key = definition.build_key("gwflow-ont-svanna", {}, *SOURCES.values())
    ontology = Ontology(**{field: files[name].file for field, name in SOURCES.items()})
    table = gwf.task(term_similarity(ontology=ontology, resources=resources, image=image), alias="svanna_similarity", key=key, result_dir=f"svanna/{key}")
    built_by = {"tool": "svanna", "from": [*SOURCES.values()]}
    return {BUILT: BundledFile(table.outputs["table"], f"../../svanna/{key}/term-pair-similarity.csv.gz", built_by=built_by, versions=table.outputs["versions"])}
