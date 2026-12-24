import math
from dataclasses import dataclass


@dataclass(frozen=True)
class FilterParameters:
    """Reads whose mean Q-score is below the cut-off are removed. It has no default, because it decides what is analyzed."""

    min_read_quality: float

    def __post_init__(self):
        if type(self.min_read_quality) not in (int, float) or not 0 <= self.min_read_quality < math.inf:
            raise ValueError("min_read_quality must be a number from 0")
