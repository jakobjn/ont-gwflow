from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For each of the two jobs, with one core. The README says what a human genome needs. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "04:00:00"
