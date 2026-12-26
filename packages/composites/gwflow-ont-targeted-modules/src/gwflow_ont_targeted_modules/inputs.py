from dataclasses import dataclass


@dataclass(frozen=True)
class ModuleReferences:
    """The reference files of the modules. The field names are those of the files in a reference bundle.

    A module whose files are missing does not run, and its result says so.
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

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("ModuleReferences needs a FASTA file and its index")
