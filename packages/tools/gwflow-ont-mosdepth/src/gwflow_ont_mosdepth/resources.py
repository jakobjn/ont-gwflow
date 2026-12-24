from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome. mosdepth holds 4 bytes for each base of the longest chromosome. The caller supplies site-specific limits."""

    cores: int = 4
    memory: str = "4g"
    walltime: str = "02:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
