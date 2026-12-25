from dataclasses import dataclass


@dataclass(frozen=True)
class CallParameters:
    """What SVPG calls. The README names the option of SVPG behind each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_support: int
    min_mapping_quality: int
    min_sv_length: int
    max_sv_length: int

    def __post_init__(self):
        for name in ("min_support", "min_sv_length", "max_sv_length"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if type(self.min_mapping_quality) is not int or self.min_mapping_quality < 0:
            raise ValueError("min_mapping_quality must be a whole number, and not negative")
        if self.max_sv_length < self.min_sv_length:
            raise ValueError("max_sv_length must not be below min_sv_length")
