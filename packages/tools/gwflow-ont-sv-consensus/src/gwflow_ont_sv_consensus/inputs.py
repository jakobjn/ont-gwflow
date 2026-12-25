from dataclasses import dataclass, fields

from gwflow_ont_samples import Callset


@dataclass(frozen=True)
class SvCallsets:
    """The structural variants of one sample, as each caller wrote them. A callset can have no records."""

    sniffles2: Callset
    cutesv: Callset
    svpg: Callset
    longcalld: Callset

    def __post_init__(self):
        callsets = [getattr(self, field.name) for field in fields(self)]
        if not all(isinstance(callset, Callset) for callset in callsets):
            raise TypeError("Expected a Callset for each caller")
        if len({callset.key for callset in callsets}) > 1:
            raise ValueError(f"The callsets are of different samples: {', '.join(callset.key for callset in callsets)}")

    @property
    def key(self):
        return self.sniffles2.key


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, its samtools index, and a BED file with the pseudoautosomal regions.

    `par_regions` is needed if the reference has chrX or chrY. Each is a path or a Retained output.
    """

    fasta: object
    fai: object
    par_regions: object | None = None

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("Reference needs a FASTA file and its index")
