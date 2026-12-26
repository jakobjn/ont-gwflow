from collections.abc import Mapping
from dataclasses import dataclass

from gwflow_ont_annotation_result import AnnotationFiles
from gwflow_ont_integrated_callset import IntegratedCallset

TOOLS = "vep", "known_variants", "annotsv", "exomiser", "svanna"


@dataclass(frozen=True)
class Annotations:
    """The integrated callset of a sample, and what each tool says about it.

    `tools` has every name of TOOLS: the files of the tool, or a sentence for the reader that says why it did not run.
    """

    callset: IntegratedCallset
    tools: Mapping[str, AnnotationFiles | str]

    def __post_init__(self):
        if not isinstance(self.callset, IntegratedCallset):
            raise TypeError("Expected an IntegratedCallset")
        if self.tools.keys() != {*TOOLS}:
            raise ValueError(f"Say for each tool what it found, or why it did not run: {', '.join(TOOLS)}")
        for name, given in self.tools.items():
            if not given or not isinstance(given, (AnnotationFiles, str)):
                raise TypeError(f"{name} needs AnnotationFiles, or a sentence that says why it did not run")


@dataclass(frozen=True)
class GeneKnowledge:
    """The files of the reference bundle that say something about genes. Without one, the result says so.

    `hpo_terms` is hp.obo, `hpo_genes` is phenotype_to_genes.txt, `gene_names` is the complete set of HGNC, and `gene_panels` is the table of the laboratory with the columns `panel` and `gene`.
    """

    hpo_terms: object | None = None
    hpo_genes: object | None = None
    gene_names: object | None = None
    gene_panels: object | None = None


@dataclass(frozen=True)
class Database:
    """A file of the reference bundle for the list of versions. `used_by` is the tool that reads it, or candidate_ranking. Without a version, the bundle does not have it."""

    name: str
    used_by: str
    version: str | None = None
    clinical_use: str | None = None
    note: str | None = None

    def __post_init__(self):
        if self.used_by not in (*TOOLS, "candidate_ranking"):
            raise ValueError(f"{self.used_by} is no tool of this pipeline")
