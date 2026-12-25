from dataclasses import dataclass, fields

from gwflow_ont_cnv_merge import MergeParameters
from gwflow_ont_cnvpytor import CnvpytorParameters
from gwflow_ont_mosdepth import DepthParameters
from gwflow_ont_qdnaseq import QdnaseqParameters
from gwflow_ont_spectre import SpectreParameters


@dataclass(frozen=True)
class CnvParameters:
    """Whether Spectre runs, and the parameters of each child. There are no defaults, because these belong to the science profile of a pipeline."""

    with_spectre: bool
    coverage: DepthParameters
    spectre: SpectreParameters
    qdnaseq: QdnaseqParameters
    cnvpytor: CnvpytorParameters
    merge: MergeParameters

    def __post_init__(self):
        for field in fields(self):
            if type(getattr(self, field.name)) is not field.type:
                raise TypeError(f"{field.name} must be {field.type.__name__}")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile: `with_spectre`, and a table with the options of each child."""
        records = {field.name: field.type for field in fields(cls) if field.name != "with_spectre"}
        return cls(**{name: records[name](**value) if name in records else value for name, value in table.items()})
