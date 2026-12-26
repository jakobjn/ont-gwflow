from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One target with two cores. 2,000 reads of the mitochondrial genome at each position need 400 MB. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "02:00:00"
