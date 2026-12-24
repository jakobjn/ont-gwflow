from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target that reads small files. The caller supplies site-specific limits."""

    memory: str = "1g"
    walltime: str = "00:10:00"
