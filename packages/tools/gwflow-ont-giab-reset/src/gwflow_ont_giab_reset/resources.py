from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For each job: one for every run, and one that downsamples them all. The caller supplies site-specific limits."""

    cores: int = 8
    memory: str = "4g"
    walltime: str = "24:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
