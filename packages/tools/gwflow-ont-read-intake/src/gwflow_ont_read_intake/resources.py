from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One core reads and filters, and the others compress the result."""

    cores: int = 4
    memory: str = "2g"
    walltime: str = "06:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
