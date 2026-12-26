from dataclasses import dataclass


@dataclass(frozen=True)
class ParakitParameters:
    """There is no default, because the value belongs to the science profile of a pipeline.

    `markers` is the number of differences between the modules around a variant from which Parakit tells which module a read shows.
    """

    markers: int

    def __post_init__(self):
        if type(self.markers) is not int or self.markers < 2:
            raise ValueError(f"markers must be an integer from 2, not {self.markers!r}")
