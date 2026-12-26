from dataclasses import dataclass, fields


class _Cores:
    def __post_init__(self):
        for field in fields(self):
            if field.name.endswith("cores") and (type(getattr(self, field.name)) is not int or getattr(self, field.name) < 1):
                raise ValueError(f"{field.name} must be a positive integer")


@dataclass(frozen=True)
class PhaseResources(_Cores):
    """For a human genome at a depth of 40. All are estimates.

    The search for methylation that differs between the two copies holds the reads of one chromosome for each core. The authors of LongPhase measured 63 GB for
    this version with 24 cores at a depth of 10, so it gets few cores and much memory.
    """

    methylation_cores: int = 4
    methylation_memory: str = "128g"
    methylation_walltime: str = "12:00:00"
    cores: int = 8
    memory: str = "64g"
    walltime: str = "08:00:00"


@dataclass(frozen=True)
class HaplotagResources(_Cores):
    """For a human genome at a depth of 40. All are estimates. The job writes the whole alignment again, so it needs as much disk as the alignment has."""

    cores: int = 8
    memory: str = "32g"
    walltime: str = "12:00:00"
