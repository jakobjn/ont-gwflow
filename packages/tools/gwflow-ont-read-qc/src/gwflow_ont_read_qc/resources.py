from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For reading one alignment from start to end. The caller supplies site-specific limits."""

    cores: int = 4
    memory: str = "1g"
    walltime: str = "02:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
