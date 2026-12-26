from dataclasses import dataclass, fields


def _check_files(record):
    if missing := [field.name for field in fields(record) if not getattr(record, field.name)]:
        raise ValueError(f"{type(record).__name__} needs {', '.join(missing)}")


@dataclass(frozen=True)
class Ontology:
    """The published files about symptoms, diseases, and genes.

    `terms` is hp.json and `diseases` is phenotype.hpoa, both of one release of HPO. `disease_genes` is mim2gene_medgen of NCBI, and `gene_names` is the complete set of HGNC.
    """

    terms: object
    diseases: object
    disease_genes: object
    gene_names: object

    __post_init__ = _check_files


@dataclass(frozen=True)
class Database:
    """The archive of SvAnna as published, such as 2605_hg38.svanna.zip, the ontology, and the table that `term_similarity` made from this ontology."""

    archive: object
    ontology: Ontology
    similarity: object

    def __post_init__(self):
        _check_files(self)
        if not isinstance(self.ontology, Ontology):
            raise TypeError("Expected an Ontology")
