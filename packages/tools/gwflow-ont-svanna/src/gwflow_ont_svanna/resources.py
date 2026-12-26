import re
from dataclasses import dataclass


class _JavaResources:
    @property
    def heap(self):
        """The limit for the objects of Java. It takes more memory than that, so a quarter stays free, and the scheduler does not stop the job."""
        megabytes = int(self.memory[:-1]) * (1024 if self.memory.endswith("g") else 1)
        return f"{megabytes * 3 // 4}m"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
        if not re.fullmatch("[1-9][0-9]*[mg]", self.memory):
            raise ValueError("memory must be whole gigabytes or megabytes, such as 32g")


@dataclass(frozen=True)
class SimilarityResources(_JavaResources):
    """For the table of all pairs of terms, which SvAnna makes with one thread. The README says why this is a guess."""

    cores: int = 1
    memory: str = "48g"
    walltime: str = "12:00:00"


@dataclass(frozen=True)
class Resources(_JavaResources):
    """For one sample. SvAnna reads the whole table of the pairs into memory. The README says what was measured."""

    cores: int = 2
    memory: str = "32g"
    walltime: str = "04:00:00"
