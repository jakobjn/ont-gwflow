from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target. It holds the small variants of a genome in memory. The caller supplies site-specific limits."""

    memory: str = "16g"
    walltime: str = "02:00:00"
