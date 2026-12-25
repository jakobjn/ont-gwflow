import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

SEX_CHROMOSOMES = "chrX", "chrY"
CALLED = re.compile(r"chr([1-9]|1[0-9]|2[0-2]|X|Y)")


@dataclass(frozen=True)
class CallingReference:
    """The reference of an alignment. `contigs` holds the length of each of its contigs, in the order of the FASTA file.

    `par_regions` is a BED file with the pseudoautosomal regions of chrX and chrY. A reference with one of these contigs needs it.
    """

    fasta: object
    fai: object
    contigs: Mapping[str, int]
    par_regions: object = None

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("CallingReference needs a FASTA file and its index")
        if not self.called:
            raise ValueError("The reference has none of chr1 to chr22, chrX, and chrY")
        if not all(type(length) is int and length > 0 for length in self.called.values()):
            raise ValueError("Each contig needs its length")
        if not self.par_regions and (diploid := [name for name in SEX_CHROMOSOMES if name in self.called]):
            raise ValueError(f"{' and '.join(diploid)} need par_regions, a BED file with the pseudoautosomal regions")

    @classmethod
    def from_index(cls, fasta, fai, par_regions=None):
        """Read the contigs from the FASTA index, which has to exist before the workflow is planned."""
        lines = Path(fai).read_text().splitlines()
        return cls(fasta, fai, {name: int(length) for name, length, *_ in (line.split("\t") for line in lines)}, par_regions)

    @property
    def called(self):
        """The contigs that are called. The README says why the others are not."""
        return {name: length for name, length in self.contigs.items() if CALLED.fullmatch(name)}
