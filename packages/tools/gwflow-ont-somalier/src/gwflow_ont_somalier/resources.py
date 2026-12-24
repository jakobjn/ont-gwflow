from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "02:00:00"
