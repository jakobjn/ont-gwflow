from collections.abc import Collection
from dataclasses import dataclass, fields


@dataclass(frozen=True)
class GateParameters:
    """The limits of the gate. There are no defaults, because they belong to the science profile of a pipeline.

    `provisional` names the values that have not been validated. The verdict marks every check that uses one of them.
    """

    min_read_n50: float
    min_depth_mapping_quality: int
    min_karyotype_depth: float
    max_copy_deviation: float
    karyotype_bin_size: int
    karyotype_bin_quantile: float
    flag_contamination: float
    stop_contamination: float
    provisional: Collection[str] = ()

    def __post_init__(self):
        if unknown := sorted(set(self.provisional) - {field.name for field in fields(self)}):
            raise ValueError(f"There is no gate parameter named {', '.join(unknown)}")
