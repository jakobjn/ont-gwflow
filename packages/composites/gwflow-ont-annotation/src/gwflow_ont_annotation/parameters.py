from dataclasses import dataclass, fields

from gwflow_ont_annotsv import AnnotsvParameters
from gwflow_ont_candidate_ranking import RankingParameters
from gwflow_ont_exomiser import ExomiserParameters
from gwflow_ont_known_variants import MatchParameters
from gwflow_ont_svanna import SvannaParameters
from gwflow_ont_vep import VepParameters


@dataclass(frozen=True)
class AnnotationParameters:
    """Which tools run, and the parameters of each and of the ranking. There are no defaults, because these belong to the science profile of a pipeline."""

    with_vep: bool
    with_known_variants: bool
    with_annotsv: bool
    with_exomiser: bool
    with_svanna: bool
    vep: VepParameters
    known_variants: MatchParameters
    annotsv: AnnotsvParameters
    exomiser: ExomiserParameters
    svanna: SvannaParameters
    candidate_ranking: RankingParameters

    def __post_init__(self):
        for field in fields(self):
            if type(getattr(self, field.name)) is not field.type:
                raise TypeError(f"{field.name} must be {field.type.__name__}")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile: a switch such as `with_annotsv`, and a table with the options of each child."""
        records = {field.name: field.type for field in fields(cls) if field.type is not bool}
        return cls(**{name: records[name](**value) if name in records else value for name, value in table.items()})
