from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """The README says what this step needs for a whole genome. It uses one core, and a second one for reading compressed files."""

    cores: int = 2
    memory: str = "2g"
    walltime: str = "04:00:00"
