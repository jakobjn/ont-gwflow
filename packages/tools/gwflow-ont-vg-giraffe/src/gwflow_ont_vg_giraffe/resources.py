from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """The caller supplies site-specific limits. The defaults of the factories are guesses for a human genome."""

    cores: int
    memory: str
    walltime: str

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")


@dataclass(frozen=True)
class CountResources(Resources):
    """`kmc_memory` is the memory in GB that KMC itself uses. It is part of the command, and must be less than `memory`."""

    kmc_memory: int

    def __post_init__(self):
        super().__post_init__()
        if type(self.kmc_memory) is not int or not 1 <= self.kmc_memory <= 1024:
            raise ValueError("kmc_memory must be an integer from 1 to 1024")
