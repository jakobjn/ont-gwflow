import re
from collections.abc import Mapping
from dataclasses import dataclass, fields
from pathlib import Path

from gwflow_ont_samples import Callset

SEX_CHROMOSOMES = "chrX", "chrY"
CALLED = re.compile(r"chr([1-9]|1[0-9]|2[0-2]|X|Y)")


@dataclass(frozen=True)
class _Files:
    """Each file is a path or a Retained output."""

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"{type(self).__name__} needs {field.name}")


@dataclass(frozen=True)
class OpenCalls:
    """A callset with tiers, and the list of the regions with calls that do not pass, which are both outputs of `support_tiers`."""

    callset: Callset
    unresolved: object

    def __post_init__(self):
        if not isinstance(self.callset, Callset):
            raise TypeError("Expected a Callset")
        if not self.unresolved:
            raise ValueError("Provide the list of unresolved regions")


@dataclass(frozen=True)
class PangenomeIndex(_Files):
    """A pangenome graph in GBZ format with GRCh38 paths, and its indexes for long reads, which `giraffe_index` of gwflow-ont-vg-giraffe makes."""

    gbz: object
    distances: object
    minimizers: object
    zipcodes: object


@dataclass(frozen=True)
class GenotypeReference:
    """The reference of the calls. `contigs` holds the length of each of its contigs, in the order of the FASTA file.

    `par_regions` is a BED file with the pseudoautosomal regions of chrX and chrY. A reference with one of these contigs needs it.
    """

    fasta: object
    fai: object
    contigs: Mapping[str, int]
    par_regions: object = None

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("GenotypeReference needs a FASTA file and its index")
        if not self.chromosomes:
            raise ValueError("The reference has none of chr1 to chr22, chrX, and chrY")
        if not self.par_regions and (found := [name for name in SEX_CHROMOSOMES if name in self.contigs]):
            raise ValueError(f"{' and '.join(found)} need par_regions, a BED file with the pseudoautosomal regions")

    @classmethod
    def from_index(cls, fasta, fai, par_regions=None):
        """Read the contigs from the FASTA index, which has to exist before the workflow is planned."""
        lines = Path(fai).read_text().splitlines()
        return cls(fasta, fai, {name: int(length) for name, length, *_ in (line.split("\t") for line in lines)}, par_regions)

    @property
    def chromosomes(self):
        """The contigs that have a job, whatever the calls are."""
        return [name for name in self.contigs if CALLED.fullmatch(name)]
