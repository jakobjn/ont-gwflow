from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For one job with one core. The README says what a human genome needs. The caller supplies site-specific limits."""

    memory: str = "2g"
    walltime: str = "01:00:00"
