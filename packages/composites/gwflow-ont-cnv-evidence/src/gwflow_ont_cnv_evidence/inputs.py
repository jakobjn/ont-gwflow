from dataclasses import dataclass


@dataclass(frozen=True)
class CnvReferences:
    """The reference files of the callers. The field names are those of the files in a reference bundle.

    A caller whose files are missing does not run, and the callset says so.
    """

    fasta: object
    fai: object
    qdnaseq_bins: object = None
    par_regions: object = None

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("CnvReferences needs a FASTA file and its index")
