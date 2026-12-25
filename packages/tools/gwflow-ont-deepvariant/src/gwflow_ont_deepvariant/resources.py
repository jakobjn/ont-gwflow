from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """For each shard of a human genome, and for the job that puts the shards together. All are estimates."""

    cores: int = 16
    memory: str = "64g"
    walltime: str = "12:00:00"
    gather_memory: str = "2g"
    gather_walltime: str = "02:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")
