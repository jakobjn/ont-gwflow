from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """The caller supplies site-specific limits. The defaults of the factories are estimates for a human genome."""

    cores: int
    memory: str
    walltime: str

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
