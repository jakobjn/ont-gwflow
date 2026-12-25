from dataclasses import dataclass, fields


@dataclass(frozen=True)
class CallParameters:
    """What longcallD calls, and the size limit between the callsets. The README names the option of longcallD behind each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_mapping_quality: int
    min_base_quality: int
    min_depth: int
    min_alt_reads: int
    min_alt_fraction: float
    caller_min_sv_length: int
    min_mosaic_reads: int
    min_mosaic_mei_reads: int
    max_mosaic_in_window: int
    mosaic_window: int
    min_sv_length: int

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if field.type is int and (type(value) is not int or value < 0):
                raise ValueError(f"{field.name} must be a whole number, and not negative")
        if type(self.min_alt_fraction) not in (int, float) or not 0 <= self.min_alt_fraction <= 1:
            raise ValueError("min_alt_fraction must be from 0 to 1")
        if not 1 <= self.caller_min_sv_length <= self.min_sv_length:
            raise ValueError("min_sv_length must be at least caller_min_sv_length. Otherwise some structural variants would have no SVTYPE.")
