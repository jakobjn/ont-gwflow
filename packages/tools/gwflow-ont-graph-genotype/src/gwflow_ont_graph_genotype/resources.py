from dataclasses import dataclass


@dataclass(frozen=True)
class WindowResources:
    """For a human genome, with one core. Both are estimates. The caller supplies site-specific limits."""

    memory: str = "2g"
    walltime: str = "01:00:00"


@dataclass(frozen=True)
class SplitResources:
    """One split for a graph in the reference store. Limits for a human graph are estimates."""

    cores: int = 1
    memory: str = "100g"
    walltime: str = "04:00:00"

    def __post_init__(self):
        if type(self.cores) is not int or self.cores < 1:
            raise ValueError("cores must be a positive integer")


@dataclass(frozen=True)
class GenotypeResources:
    """For the graph of the Human Pangenome Reference Consortium. All are estimates, because no run has used this graph yet.

    `map` loads the graph with its indexes once for the whole sample. The others are for the job of one chromosome.
    """

    map_cores: int = 16
    map_memory: str = "200g"
    map_walltime: str = "08:00:00"
    cores: int = 4
    memory: str = "32g"
    walltime: str = "04:00:00"

    def __post_init__(self):
        for name in ("map_cores", "cores"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
