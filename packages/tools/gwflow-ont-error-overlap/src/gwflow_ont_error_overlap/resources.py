from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For the tables of a whole genome. The program uses one core. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "01:00:00"
