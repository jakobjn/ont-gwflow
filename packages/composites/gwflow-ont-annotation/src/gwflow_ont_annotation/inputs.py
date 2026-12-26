from collections.abc import Mapping
from dataclasses import dataclass, field

from gwflow_ont_candidate_ranking import Database
from gwflow_ont_known_variants import DATABASES

# The files that each child reads and whose versions the result lists, by their names in a reference bundle
READS = {
    "vep": ("fasta", "genes_gff3"),
    "known_variants": DATABASES,
    "annotsv": ("annotsv_annotations",),
    "exomiser": ("exomiser_hg38", "exomiser_phenotype"),
    "svanna": ("svanna_db", "svanna_similarity", "hpo_json", "hpo_annotations", "mim2gene", "gene_names"),
    "candidate_ranking": ("hpo_terms", "hpo_genes", "gene_names", "gene_panels"),
}


@dataclass(frozen=True)
class AnnotationReferences:
    """The reference files of the annotation. The field names are those of the files in a reference bundle.

    A tool whose files are missing does not run, and the result says so. `sources` has what the bundle says about each file by its field name: `version`, `clinical_use`, and `note`.
    """

    fasta: object
    fai: object
    genes_gff3: object = None
    colorsdb_small_vcf: object = None
    colorsdb_sv_vcf: object = None
    ont1000g_sv_vcf: object = None
    gnomad_small_vcf: object = None
    gnomad_sv_vcf: object = None
    clinvar_vcf: object = None
    annotsv_annotations: object = None
    exomiser_hg38: object = None
    exomiser_phenotype: object = None
    svanna_db: object = None
    svanna_similarity: object = None
    hpo_json: object = None
    hpo_annotations: object = None
    mim2gene: object = None
    gene_names: object = None
    hpo_terms: object = None
    hpo_genes: object = None
    gene_panels: object = None
    sources: Mapping[str, Mapping[str, str]] = field(default_factory=dict)

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("AnnotationReferences needs a FASTA file and its index")

    def files(self, child):
        """The files of a child that are there, by their names."""
        return {name: getattr(self, name) for name in READS[child] if getattr(self, name)}

    @property
    def databases(self):
        """What the result says about the version and the terms of each file, also of one that is missing."""
        return [self._database(name, child) for child, names in READS.items() for name in names]

    def _database(self, name, child):
        if not getattr(self, name):
            return Database(name, child)
        source = self.sources.get(name, {})
        # Only a file that the reference pipeline made itself has no source.
        return Database(name, child, source.get("version", "Made by the reference pipeline"), source.get("clinical_use"), source.get("note"))
