from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field


@dataclass(frozen=True)
class Release:
    """What made the results: the versions of the pipeline and of its science profile, and the release of the reference bundle."""

    pipeline: str
    science_profile: int
    reference_bundle: str


@dataclass(frozen=True)
class Acceptance:
    """The acceptance record of a release: its name, and the date."""

    record: str
    accepted_on: str


@dataclass(frozen=True)
class ReportParameters:
    """What the report says besides the results. Without an acceptance record, every part of it says that it is not validated.

    `not_accepted` is the reason why there is no acceptance record. `not_shown` has the kind of variant in each result that was reviewed but that
    the report cannot show, by the name of the result. `not_assessed` lists what the pipeline does not look for, and `provisional` the values
    without validation by stage and name.
    """

    release: Release
    acceptance: Acceptance | None = None
    not_accepted: str = "This release has no acceptance record."
    not_shown: Mapping[str, str] = field(default_factory=dict)
    not_assessed: Sequence[str] = ()
    provisional: Mapping[str, Mapping[str, object]] = field(default_factory=dict)

    def __post_init__(self):
        if not isinstance(self.release, Release) or not isinstance(self.acceptance, Acceptance | None) or not self.not_accepted:
            raise TypeError("Expected a Release, and an Acceptance or the reason why there is none")
