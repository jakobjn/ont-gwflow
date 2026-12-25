from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target that reads the whole alignment. The caller supplies site-specific limits."""

    memory: str = "16g"
    walltime: str = "12:00:00"
