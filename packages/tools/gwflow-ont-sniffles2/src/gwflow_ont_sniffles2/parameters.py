from dataclasses import dataclass


@dataclass(frozen=True)
class CallParameters:
    """What Sniffles2 calls. The README names the option of Sniffles2 behind each value.

    `min_support` is a number of reads, or `auto`, which lets Sniffles2 choose it from the depth.
    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_support: int | str
    min_mapping_quality: int
    min_sv_length: int

    def __post_init__(self):
        if self.min_support != "auto" and (type(self.min_support) is not int or self.min_support < 1):
            raise ValueError("min_support must be auto or a positive integer")
        if type(self.min_mapping_quality) is not int or self.min_mapping_quality < 0:
            raise ValueError("min_mapping_quality must be a whole number, and not negative")
        if type(self.min_sv_length) is not int or self.min_sv_length < 1:
            raise ValueError("min_sv_length must be a positive integer")
