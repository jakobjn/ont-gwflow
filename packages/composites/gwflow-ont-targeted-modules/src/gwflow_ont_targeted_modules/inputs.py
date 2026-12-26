from collections.abc import Mapping
from dataclasses import dataclass, field

from gwflow_ont_modkit import ImprintedRegions
from gwflow_ont_repeats import RepeatCatalogue


@dataclass(frozen=True)
class ModuleReferences:
    """The reference files of the modules. The field names are those of the files in a reference bundle.

    A module whose files are missing does not run, and its result says so. `versions` has the version of each file by its field name. The results of the repeats and of the
    methylation name that of their list.
    """

    fasta: object
    fai: object
    locityper_loci: object = None
    locityper_kmers: object = None
    locityper_db: object = None
    parakit_graph: object = None
    parakit_nodes: object = None
    parakit_config: object = None
    parakit_clinvar: object = None
    mitoscope_fasta: object = None
    mitoscope_kmers_pre: object = None
    mitoscope_kmers_suf: object = None
    strchive_loci: object = None
    tandem_repeats_bed: object = None
    imprinted_regions: object = None
    versions: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("ModuleReferences needs a FASTA file and its index")

    @property
    def repeat_catalogue(self):
        return RepeatCatalogue(self.strchive_loci, self.versions.get("strchive_loci"))

    @property
    def imprinted(self):
        return ImprintedRegions(self.imprinted_regions, self.versions.get("imprinted_regions"))
