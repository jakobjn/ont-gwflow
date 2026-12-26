from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """The program uses one core, and seconds. The caller supplies site-specific limits."""

    memory: str = "1g"
    walltime: str = "00:10:00"
