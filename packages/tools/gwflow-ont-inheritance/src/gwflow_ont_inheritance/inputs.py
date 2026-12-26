from dataclasses import dataclass

from gwflow_ont_family_result import CAUSES
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import AlignedSample


@dataclass(frozen=True)
class Person:
    """The integrated callset of one sample, and its alignment with the haplotype of each read (the tags HP and PS)."""

    calls: IntegratedCallset
    alignment: AlignedSample

    def __post_init__(self):
        if not isinstance(self.calls, IntegratedCallset) or not isinstance(self.alignment, AlignedSample):
            raise TypeError("Expected IntegratedCallset and AlignedSample")
        if self.calls.key != self.alignment.key:
            raise ValueError(f"The callset and the alignment are of different samples: {self.calls.key}, {self.alignment.key}")


@dataclass(frozen=True)
class Parent(Person):
    """A parent who can be compared. `secondary_findings` is the consent of this parent from the run manifest."""

    secondary_findings: bool


@dataclass(frozen=True)
class NotCompared:
    """A parent who cannot be compared, with one of the CAUSES of gwflow-ont-family-result."""

    cause: str

    def __post_init__(self):
        if self.cause not in CAUSES:
            raise ValueError(f"The cause must be {', '.join(CAUSES)}, not {self.cause!r}")


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file with its index, the tandem repeats, and the pseudoautosomal regions. A reference without chrX and chrY needs no such regions."""

    fasta: object
    fai: object
    tandem_repeats: object
    par_regions: object | None = None

    def __post_init__(self):
        if not self.fasta or not self.fai or not self.tandem_repeats:
            raise ValueError("Reference needs a FASTA file, its index, and a BED file with the tandem repeats")
