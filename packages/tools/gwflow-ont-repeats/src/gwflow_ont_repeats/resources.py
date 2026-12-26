from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One target. Only STRdust uses more than one core. The caller supplies site-specific limits."""

    cores: int = 2
    memory: str = "4g"
    walltime: str = "01:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive whole number")
