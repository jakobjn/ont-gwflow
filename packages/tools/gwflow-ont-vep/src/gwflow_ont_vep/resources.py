from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """`cores`, `memory`, and `walltime` are for VEP. The other two jobs have one core. The README says what a human genome needs."""

    cores: int = 4
    memory: str = "8g"
    walltime: str = "08:00:00"
    small_memory: str = "2g"
    small_walltime: str = "01:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
