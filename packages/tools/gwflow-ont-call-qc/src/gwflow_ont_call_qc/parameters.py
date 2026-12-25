from dataclasses import dataclass, fields


@dataclass(frozen=True)
class CountParameters:
    """There are no defaults, because these values belong to the science profile of a pipeline.

    A base is callable if its genotype has at least the quality `min_callable_genotype_quality`. A ratio of fewer than
    `min_snvs_for_ratios` variants is not measured, because chance decides it.
    """

    min_callable_genotype_quality: int
    min_snvs_for_ratios: int

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if type(value) is not int or value < 1:
                raise ValueError(f"{field.name} must be a positive integer")
