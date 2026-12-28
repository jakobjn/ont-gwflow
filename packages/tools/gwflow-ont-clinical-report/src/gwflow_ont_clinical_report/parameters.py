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
    """The acceptance record of a release: its name, the date, the classes of variants, and the benchmark campaigns behind them.

    Each class has at least `key`, `title`, `claimable`, `sensitivity`, `precision`, and `scope`, as in the schema of the record. A class that cannot be claimed keeps the mark. The report finds the class of a
    variant by the key, and the README has the keys that it knows.
    """

    record: str
    accepted_on: str
    classes: Sequence[Mapping]
    campaigns: Sequence[Mapping] = ()

    def __post_init__(self):
        if not any(entry["claimable"] for entry in self.classes):
            raise ValueError("An acceptance needs a class of variants that can be claimed")
        campaigns = {(campaign["sha256"], campaign["genome"]) for campaign in self.campaigns}
        for entry in self.classes:
            scope = entry["scope"]
            if scope:
                if (scope["campaign_sha256"], scope["genome"]) not in campaigns:
                    raise ValueError("The scope of a class names a campaign that the acceptance does not have")
            elif entry["claimable"] and any(measure and measure["shown_by"] == "scores" for measure in (entry["sensitivity"], entry["precision"])):
                raise ValueError("A claim based on scores needs their scope")


@dataclass(frozen=True)
class PageLimits:
    """How much the review page shows. The table of candidates always has all of them, and no value here decides about a candidate.

    `best` and `of_group` are the numbers of candidates by rank: of all, and of each group with a limit. `new_variants` is the number of variants that can be new. `flank_bases` are shown on both
    sides of a place, and a variant longer than `whole_bases` is shown at its two ends.
    """

    best: int
    of_group: int
    new_variants: int
    flank_bases: int
    whole_bases: int

    def __post_init__(self):
        for name, value in vars(self).items():
            if type(value) is not int or value < 1:
                raise ValueError(f"{name} must be a whole number of at least 1")


@dataclass(frozen=True)
class ReviewParameters:
    """What the review page says besides the results. `titles` has a title for each module of the targeted analysis, by its name.

    `not_accepted` is the reason why there is no acceptance record. Without a record, every part of the page says that nothing is validated.
    """

    release: Release
    limits: PageLimits
    titles: Mapping[str, str]
    acceptance: Acceptance | None = None
    not_accepted: str = "This release has no acceptance record."

    def __post_init__(self):
        if not isinstance(self.limits, PageLimits):
            raise TypeError("Expected PageLimits")
        _check(self)


@dataclass(frozen=True)
class ReportParameters:
    """What the report says besides the results. Without an acceptance record, every part of it says that it is not validated.

    `not_accepted` is the reason why there is no acceptance record, and `provisional` has the values without validation by stage and name.
    """

    release: Release
    acceptance: Acceptance | None = None
    not_accepted: str = "This release has no acceptance record."
    provisional: Mapping[str, Mapping[str, object]] = field(default_factory=dict)

    def __post_init__(self):
        _check(self)


def _check(parameters):
    if not isinstance(parameters.release, Release) or not isinstance(parameters.acceptance, Acceptance | None) or not parameters.not_accepted:
        raise TypeError("Expected a Release, and an Acceptance or the reason why there is none")
