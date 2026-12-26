from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One target with one core, because Parakit runs GraphAligner with one thread. 30 reads at each position take four minutes. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "04:00:00"
