from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One job with two processes: one decompresses, and one counts. All are estimates for a human genome. The caller supplies site-specific limits."""

    memory: str = "1g"
    walltime: str = "02:00:00"
