from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One single-threaded target. The review reads every result once, also the alignment, so it needs more time than the report."""

    memory: str = "2g"
    walltime: str = "01:00:00"
