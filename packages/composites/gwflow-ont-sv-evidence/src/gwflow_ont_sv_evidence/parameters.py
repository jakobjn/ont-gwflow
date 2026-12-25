from dataclasses import dataclass, fields

from gwflow_ont_cutesv import CallParameters as CutesvParameters
from gwflow_ont_sniffles2 import CallParameters as Sniffles2Parameters
from gwflow_ont_sv_consensus import ConsensusParameters
from gwflow_ont_svpg import CallParameters as SvpgParameters


@dataclass(frozen=True)
class SvParameters:
    """The parameters of each child. The package of a child describes them."""

    sniffles2: Sniffles2Parameters
    cutesv: CutesvParameters
    svpg: SvpgParameters
    consensus: ConsensusParameters

    def __post_init__(self):
        if wrong := [field.name for field in fields(self) if not isinstance(getattr(self, field.name), field.type)]:
            raise TypeError(f"The parameters of {', '.join(wrong)} are not a record of that package")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile, which has a table with the options of each child."""
        records = {field.name: field.type for field in fields(cls)}
        return cls(**{name: records[name](**options) if name in records else options for name, options in table.items()})
