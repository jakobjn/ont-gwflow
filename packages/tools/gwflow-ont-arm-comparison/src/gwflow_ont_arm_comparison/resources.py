from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For the scores of six whole genomes in three arms. The program uses one core. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "04:00:00"
