from dataclasses import dataclass, fields

from gwflow_ont_aardvark import MergeParameters
from gwflow_ont_support_tiers import TierParameters


@dataclass(frozen=True)
class BackboneParameters:
    """The parameters of each child. The package of a child describes them."""

    merge: MergeParameters
    tiers: TierParameters

    def __post_init__(self):
        if wrong := [field.name for field in fields(self) if not isinstance(getattr(self, field.name), field.type)]:
            raise TypeError(f"The parameters of {', '.join(wrong)} are not a record of that package")

    @classmethod
    def from_profile(cls, table):
        """The parameters in a table of a science profile, which has a table with the options of each child."""
        records = {field.name: field.type for field in fields(cls)}
        return cls(**{name: records[name](**options) if name in records else options for name, options in table.items()})
