from dataclasses import dataclass


@dataclass(frozen=True)
class BinDepths:
    """The depth of equal bins from mosdepth: its `regions.bed.gz` and its `mosdepth.summary.txt`."""

    bed: object
    summary: object

    def __post_init__(self):
        if not self.bed or not self.summary:
            raise ValueError("BinDepths needs a BED file and a summary")
