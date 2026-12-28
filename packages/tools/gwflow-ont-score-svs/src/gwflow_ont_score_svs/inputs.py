import re
from collections.abc import Mapping
from dataclasses import dataclass, field, fields

from gwflow_ont_scores import GENOMES, Origin, TruthSet

STRATUM = re.compile("[A-Za-z0-9_.-]+")


class Files:
    """A group of files. Each is a path or a Retained output, and none can be left out."""

    def __post_init__(self):
        for item in fields(self):
            if not getattr(self, item.name):
                raise ValueError(f"{type(self).__name__} needs {item.name}")


@dataclass(frozen=True)
class GenomeReference(Files):
    """The uncompressed FASTA file of the calls and the truth, and its samtools index."""

    fasta: object
    fai: object


@dataclass(frozen=True)
class VariantCalls(Files):
    """The VCF of a caller or a merge stage. `callset` is its Instance key, and `origin` says from which reads its calls are. Only records whose FILTER has no other value than `filters` are calls."""

    callset: str
    vcf: object
    origin: Origin
    filters: tuple[str, ...] = ("PASS", ".")

    def __post_init__(self):
        super().__post_init__()
        if isinstance(self.filters, str):
            raise ValueError("filters must be a list of FILTER values")


@dataclass(frozen=True)
class DepthCalls:
    """The CNV callset, which is a JSON document. `callset` is its Instance key. Without `caller`, the merged variants are the calls."""

    callset: str
    cnvs: object
    origin: Origin
    caller: str | None = None

    def __post_init__(self):
        if not (self.callset and self.cnvs and self.origin):
            raise ValueError("DepthCalls needs callset, cnvs, and origin")


@dataclass(frozen=True)
class Benchmark:
    """The truth of one genome. `strata` holds a sorted BED file, plain or compressed, by the name of each stratum."""

    truth: TruthSet
    strata: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self):
        if self.truth.genome not in GENOMES:
            raise ValueError(f"{self.truth.genome} is not a benchmark genome")
        for name in self.strata:
            if not STRATUM.fullmatch(name) or name == "all":
                raise ValueError(f"{name} cannot be the name of a stratum")
