from dataclasses import dataclass, fields


@dataclass(frozen=True)
class SexChromosomeReference:
    """The reference genome with its index, and a BED file with the pseudoautosomal regions of chrX and chrY.

    The genome must mask the pseudoautosomal regions of chrY, so that the reads from both chromosomes are on chrX.
    """

    fasta: object
    fai: object
    par_regions: object

    def __post_init__(self):
        for field in fields(self):
            if not getattr(self, field.name):
                raise ValueError(f"SexChromosomeReference needs {field.name}")
