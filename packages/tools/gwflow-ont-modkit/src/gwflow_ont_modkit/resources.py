from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """One target. The caller supplies site-specific limits."""

    cores: int = 2
    memory: str = "8g"
    walltime: str = "02:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive whole number")
