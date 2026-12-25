from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome. All are estimates. The caller supplies site-specific limits."""

    cores: int = 16
    memory: str = "64g"
    walltime: str = "12:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
