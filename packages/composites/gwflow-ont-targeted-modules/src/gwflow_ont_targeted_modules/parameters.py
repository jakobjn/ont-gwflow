from dataclasses import dataclass, fields

from gwflow_ont_homozygosity import HomozygosityParameters
from gwflow_ont_locityper import GenotypeParameters
from gwflow_ont_mitoscope import MitoscopeParameters
from gwflow_ont_parakit import ParakitParameters


@dataclass(frozen=True)
class ModuleParameters:
    """Which modules run, and the parameters of each. There are no defaults, because these belong to the science profile of a pipeline."""

    with_locityper: bool
    with_parakit: bool
    with_mitoscope: bool
    with_homozygosity: bool
    locityper: GenotypeParameters
    parakit: ParakitParameters
    mitoscope: MitoscopeParameters
    homozygosity: HomozygosityParameters

    def __post_init__(self):
        for field in fields(self):
            if type(getattr(self, field.name)) is not field.type:
                raise TypeError(f"{field.name} must be {field.type.__name__}")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile: a switch such as `with_mitoscope`, and a table with the options of each module."""
        records = {field.name: field.type for field in fields(cls) if field.type is not bool}
        return cls(**{name: records[name](**value) if name in records else value for name, value in table.items()})
