from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome, with one core. Both are estimates. The caller supplies site-specific limits."""

    memory: str = "2g"
    walltime: str = "02:00:00"
