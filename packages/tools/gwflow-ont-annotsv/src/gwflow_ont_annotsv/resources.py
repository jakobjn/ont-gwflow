from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One core, because AnnotSV has no option for more. The README says what is known about the memory and the time."""

    memory: str = "16g"
    walltime: str = "08:00:00"
