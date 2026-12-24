from dataclasses import dataclass
from pathlib import PurePath


@dataclass(frozen=True)
class ReferenceFasta:
    """An uncompressed reference, as a path or a retained output."""

    fasta: object

    def __post_init__(self):
        if isinstance(self.fasta, (str, PurePath)) and PurePath(self.fasta).suffix not in (".fa", ".fasta", ".fna"):
            raise ValueError("Provide an uncompressed FASTA file")


@dataclass(frozen=True)
class ReferenceIndex:
    """A minimap2 index, as a path or a retained output, and the preset that it was built with."""

    mmi: object
    preset: str
