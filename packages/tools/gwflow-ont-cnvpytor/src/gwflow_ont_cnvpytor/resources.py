from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target that reads chrX and chrY. The caller supplies site-specific limits."""

    memory: str = "8g"
    walltime: str = "06:00:00"
