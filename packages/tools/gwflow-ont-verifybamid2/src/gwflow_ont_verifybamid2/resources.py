from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome and a panel of 10,000 to 100,000 markers. The caller supplies site-specific limits."""

    cores: int = 4
    memory: str = "4g"
    walltime: str = "02:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
