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
class PreparedCallset(Files):
    """What `prepared_callset` retains."""

    vcf: object
    tbi: object
    counts: object


@dataclass(frozen=True)
class GenomeReference(Files):
    """The uncompressed FASTA file of the calls and the truth, and its samtools index."""

    fasta: object
    fai: object


@dataclass(frozen=True)
class Scored:
    """One callset to score. `callset` is its Instance key, and `origin` says from which reads its calls are. `strata` holds a BED file, plain or compressed, by the name of each stratum."""

    callset: str
    calls: PreparedCallset
    truth: TruthSet
    prepared_truth: PreparedCallset
    origin: Origin
    strata: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self):
        if not self.callset:
            raise ValueError("Scored needs the key of the callset")
        if not isinstance(self.origin, Origin):
            raise TypeError("Expected Origin")
        if self.truth.genome not in GENOMES:
            raise ValueError(f"{self.truth.genome} is not a benchmark genome")
        for name in self.strata:
            if not STRATUM.fullmatch(name) or name in ("all", "CONF") or name.startswith("TS_"):
                raise ValueError(f"{name} cannot be the name of a stratum")
