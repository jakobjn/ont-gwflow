import re
from dataclasses import dataclass


class _JavaMemory:
    @property
    def heap(self):
        """The limit for the objects of Java. It takes more memory than that, so a quarter stays free, and the scheduler does not stop the job."""
        return f"{int(self.memory[:-1]) * 768}m"

    def __post_init__(self):
        if not re.fullmatch("[1-9][0-9]*g", self.memory):
            raise ValueError("memory must be whole gigabytes, such as 32g")


@dataclass(frozen=True)
class SimilarityResources(_JavaMemory):
    """For the table of all pairs of terms. The README says why this is a guess."""

    memory: str = "48g"
    walltime: str = "12:00:00"


@dataclass(frozen=True)
class Resources(_JavaMemory):
    """For one sample. SvAnna reads the whole table of the pairs into memory. The README says what was measured."""

    cores: int = 2
    memory: str = "32g"
    walltime: str = "04:00:00"

    def __post_init__(self):
        super().__post_init__()
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
