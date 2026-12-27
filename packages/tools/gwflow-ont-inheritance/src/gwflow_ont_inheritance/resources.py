from dataclasses import dataclass


@dataclass(frozen=True)
class CheckResources:
    """For one core. The README says what an invented genome of full size needs. The caller supplies site-specific limits."""

    memory: str = "4g"
    walltime: str = "02:00:00"


@dataclass(frozen=True)
class Resources:
    """Each core works on another chromosome, and has the variants of three people on it in memory. The README says what an invented genome of full size needs. The caller supplies site-specific limits."""

    cores: int = 4
    memory: str = "10g"
    walltime: str = "08:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
