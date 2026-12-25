from dataclasses import dataclass, fields

from gwflow_ont_aardvark import MergeParameters
from gwflow_ont_graph_genotype import GenotypeParameters, WindowParameters
from gwflow_ont_support_tiers import TierParameters


@dataclass(frozen=True)
class BackboneParameters:
    """The parameters of each child that has some. The package of a child describes them. `tiers` is also for `resolve`, which gives the tiers again."""

    merge: MergeParameters
    tiers: TierParameters
    windows: WindowParameters
    graph: GenotypeParameters

    def __post_init__(self):
        if wrong := [field.name for field in fields(self) if not isinstance(getattr(self, field.name), field.type)]:
            raise TypeError(f"The parameters of {', '.join(wrong)} are not a record of that package")
        if self.windows.min_homopolymer_length != self.graph.min_homopolymer_length:
            raise ValueError("min_homopolymer_length must be the same for windows and graph")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile, which has a table with the options of each child."""
        records = {field.name: field.type for field in fields(cls)}
        return cls(**{name: records[name](**options) if name in records else options for name, options in table.items()})
