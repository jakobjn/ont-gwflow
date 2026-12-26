from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One target. Severus holds all alignments in memory. The caller supplies site-specific limits."""

    cores: int = 8
    memory: str = "64g"
    walltime: str = "08:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive whole number")
