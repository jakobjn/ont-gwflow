from dataclasses import dataclass


@dataclass(frozen=True)
class WindowDepths:
    """A compressed BED file with the depth of windows on chr1 to chr22, chrX, and chrY in its last column.

    mosdepth writes such a file as `regions.bed.gz`. The windows must be sorted, and leave out the sequence that chrX and chrY share.
    """

    bed: object

    def __post_init__(self):
        if not self.bed:
            raise ValueError("WindowDepths needs a BED file")


@dataclass(frozen=True)
class NotMeasured:
    """Why there are no window depths. The Task then still retains a karyotype document, so that callers always have one."""

    reason: str

    def __post_init__(self):
        if not self.reason:
            raise ValueError("NotMeasured needs a reason")
