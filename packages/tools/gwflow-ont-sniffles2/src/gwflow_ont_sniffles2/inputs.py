from dataclasses import dataclass


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, its samtools index, and a BED file with its tandem repeats.

    Each is a path or a Retained output.
    """

    fasta: object
    fai: object
    tandem_repeats: object

    def __post_init__(self):
        if not self.fasta or not self.fai or not self.tandem_repeats:
            raise ValueError("Reference needs a FASTA file, its index, and a BED file with the tandem repeats")
