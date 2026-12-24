"""Records of the files that one Task hands to another. Each file is a path or a Retained output."""

from collections.abc import Mapping
from dataclasses import dataclass, fields


@dataclass(frozen=True)
class _Files:
    key: str

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"{type(self).__name__} needs {field.name}")


@dataclass(frozen=True)
class SampleReads(_Files):
    """One sample's filtered uBAM files by run key: what every aligner takes. A file may hold no reads."""

    runs: Mapping[str, object]

    def __post_init__(self):
        super().__post_init__()
        if not self.runs or not all(self.runs.values()):
            raise ValueError("SampleReads needs a file for each run")


@dataclass(frozen=True)
class AlignedSample(_Files):
    """One sample's sorted alignment and its index. The Instance key also names the arm, as in S1.A3."""

    bam: object
    bai: object


@dataclass(frozen=True)
class Callset(_Files):
    """One compressed VCF and its index."""

    vcf: object
    tbi: object
