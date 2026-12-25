from dataclasses import dataclass


@dataclass(frozen=True)
class CallParameters:
    """What cuteSV calls. The README names the option of cuteSV behind each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_support: int
    min_mapping_quality: int
    min_sv_length: int
    max_sv_length: int
    max_cluster_bias_ins: int
    diff_ratio_merging_ins: float
    max_cluster_bias_del: int
    diff_ratio_merging_del: float

    def __post_init__(self):
        for name in ("min_support", "min_sv_length", "max_sv_length", "max_cluster_bias_ins", "max_cluster_bias_del"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if type(self.min_mapping_quality) is not int or self.min_mapping_quality < 0:
            raise ValueError("min_mapping_quality must be a whole number, and not negative")
        if self.max_sv_length < self.min_sv_length:
            raise ValueError("max_sv_length must not be below min_sv_length")
        for name in ("diff_ratio_merging_ins", "diff_ratio_merging_del"):
            if type(getattr(self, name)) not in (int, float) or not 0 <= getattr(self, name) <= 1:
                raise ValueError(f"{name} must be a number from 0 to 1")
