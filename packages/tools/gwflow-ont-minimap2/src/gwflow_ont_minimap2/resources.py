from dataclasses import dataclass


def _check(cores):
    if type(cores) is not int or cores < 1:
        raise ValueError("cores must be a positive integer")


@dataclass(frozen=True)
class Resources:
    """For indexing a human genome. The caller supplies site-specific limits. Minimap2 indexes with at most 3 threads."""

    cores: int = 3
    memory: str = "16g"
    walltime: str = "01:00:00"

    def __post_init__(self):
        _check(self.cores)


@dataclass(frozen=True)
class AlignResources:
    """For aligning one run to a human genome. Every run gets a job of its own with these resources."""

    cores: int = 16
    memory: str = "40g"
    walltime: str = "24:00:00"

    def __post_init__(self):
        _check(self.cores)
