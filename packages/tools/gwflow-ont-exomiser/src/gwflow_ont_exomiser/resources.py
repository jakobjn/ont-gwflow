import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """Exomiser has no option for its threads. `cores` is what Java may use. The README says what is known about a genome."""

    cores: int = 2
    memory: str = "32g"
    walltime: str = "12:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
        if not re.fullmatch("[1-9][0-9]*[mg]", self.memory):
            raise ValueError("memory must be whole gigabytes or megabytes, such as 32g")

    @property
    def heap(self):
        """The limit for the objects of Java. It takes more memory than that, so a quarter stays free, and the scheduler does not stop the job."""
        megabytes = int(self.memory[:-1]) * (1024 if self.memory.endswith("g") else 1)
        return f"{megabytes * 3 // 4}m"
