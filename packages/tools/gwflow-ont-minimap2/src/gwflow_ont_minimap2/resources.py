from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome. The caller supplies site-specific limits. Minimap2 indexes with at most 3 threads."""

    cores: int = 3
    memory: str = "16g"
    walltime: str = "01:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
