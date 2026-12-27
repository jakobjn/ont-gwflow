from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For a human genome. All are estimates. The caller supplies site-specific limits."""

    cores: int = 8
    memory: str = "32g"
    walltime: str = "06:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")


@dataclass(frozen=True)
class JointResources(Resources):
    """For a family of three. It reads no alignment. All are estimates."""

    cores: int = 2
    memory: str = "8g"
    walltime: str = "02:00:00"
