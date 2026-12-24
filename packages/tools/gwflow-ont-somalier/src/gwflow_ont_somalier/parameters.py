from dataclasses import dataclass


@dataclass(frozen=True)
class IdentityParameters:
    """The lowest number of compared sites that is judged. It has no default, because it belongs to the science profile of a pipeline."""

    min_sites: int

    def __post_init__(self):
        if type(self.min_sites) is not int or self.min_sites < 1:
            raise ValueError("min_sites must be a positive integer")
