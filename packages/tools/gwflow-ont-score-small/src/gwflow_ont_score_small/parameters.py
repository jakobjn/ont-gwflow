from dataclasses import dataclass


@dataclass(frozen=True)
class SizeLimit:
    """Variants whose length changes by `min_sv_length` or more are structural, so they are not scored here. It has no default,
    because the truth and every callset must be split at the length that the callers use."""

    min_sv_length: int

    def __post_init__(self):
        if type(self.min_sv_length) is not int or self.min_sv_length < 2:
            raise ValueError("min_sv_length must be a whole number of at least 2")
