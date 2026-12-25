from dataclasses import dataclass


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, and its samtools index. Each is a path or a Retained output."""

    fasta: object
    fai: object

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("Reference needs a FASTA file and its index")
