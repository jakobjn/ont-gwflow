import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

CHECKSUM = re.compile(r"(md5:[0-9a-f]{32}|sha256:[0-9a-f]{64})")


@dataclass(frozen=True)
class AlignedRun:
    """The BAM file of one flow cell, and its checksum as the publisher states it: `md5:` or `sha256:`, and the digits."""

    run_id: str
    path: str | Path
    checksum: str

    def __post_init__(self):
        if not self.run_id or not self.path or not CHECKSUM.fullmatch(self.checksum):
            raise ValueError("AlignedRun needs a run ID, a path, and a checksum such as md5: and 32 digits")


@dataclass(frozen=True)
class UnalignedRun:
    """The reads of one flow cell that never were in an alignment, as a uBAM file that another Task checked. gwflow follows that file."""

    reads: object

    def __post_init__(self):
        if not self.reads:
            raise ValueError("UnalignedRun needs its reads")


@dataclass(frozen=True)
class GenomeRuns:
    """All runs of one genome by run key. The depth is measured over them together."""

    key: str
    runs: Mapping[str, AlignedRun | UnalignedRun]

    def __post_init__(self):
        if not self.key or not self.runs:
            raise ValueError("GenomeRuns needs a key and at least one run")


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file whose size turns bases into a depth, as a path or a Retained output."""

    fasta: object

    def __post_init__(self):
        if not self.fasta:
            raise ValueError("Reference needs a FASTA file")
