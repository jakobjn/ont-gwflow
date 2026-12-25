from collections.abc import Collection
from dataclasses import dataclass, fields

from gwflow_ont_call_qc import CountParameters
from gwflow_ont_cnv_evidence import CnvParameters
from gwflow_ont_deepvariant import DeepVariantParameters
from gwflow_ont_longcalld import CallParameters as LongcalldParameters
from gwflow_ont_sv_evidence import SvParameters


@dataclass(frozen=True)
class CallerParameters:
    """The parameters of each caller, by its alias in the composite."""

    deepvariant: DeepVariantParameters
    longcalld: LongcalldParameters
    sv: SvParameters
    cnv: CnvParameters


@dataclass(frozen=True)
class GateParameters:
    """The limits of the gate. There are no defaults, because they belong to the science profile of a pipeline.

    The first two decide how the calls are counted. No limit may assume a sequencing depth. `provisional` names the values that have
    not been validated. The verdict marks every check that uses one of them.
    """

    min_callable_genotype_quality: int
    min_snvs_for_ratios: int
    flag_many_snvs: int
    stop_many_snvs: int
    stop_low_ti_tv: float
    flag_low_ti_tv: float
    flag_high_ti_tv: float
    stop_high_ti_tv: float
    flag_low_het_hom: float
    flag_high_het_hom: float
    flag_chrx_difference: float
    provisional: Collection[str] = ()

    def __post_init__(self):
        if unknown := sorted(set(self.provisional) - {field.name for field in fields(self)}):
            raise ValueError(f"There is no gate parameter named {', '.join(unknown)}")

    @property
    def counting(self):
        return CountParameters(self.min_callable_genotype_quality, self.min_snvs_for_ratios)
