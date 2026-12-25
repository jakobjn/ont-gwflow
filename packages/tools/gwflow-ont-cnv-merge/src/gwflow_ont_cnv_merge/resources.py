from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target that reads small documents. The caller supplies site-specific limits."""

    memory: str = "1g"
    walltime: str = "00:10:00"
