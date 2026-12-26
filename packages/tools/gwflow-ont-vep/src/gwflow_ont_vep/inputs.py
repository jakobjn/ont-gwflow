from dataclasses import dataclass


@dataclass(frozen=True)
class Genome:
    """The genome of the callset with its index, and the genes of GENCODE as a GFF3 file."""

    fasta: object
    fai: object
    genes_gff3: object

    def __post_init__(self):
        for name, path in vars(self).items():
            if not path:
                raise ValueError(f"Genome needs {name}")
