import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a whole genome. `memory` is in whole GB, because the scorers must be told how much they may use. The caller supplies site-specific limits."""

    cores: int = 8
    memory: str = "48g"
    walltime: str = "12:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
        if not re.fullmatch("[1-9][0-9]*g", self.memory):
            raise ValueError("memory must be in whole GB, such as 48g")

    @property
    def scorer_gigabytes(self):
        """What a scorer may use for its main data. The rest is for everything else in the job."""
        return max(1, int(self.memory[:-1]) // 2)
