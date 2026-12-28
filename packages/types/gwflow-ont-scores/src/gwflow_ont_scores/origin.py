"""Where the scored calls come from."""

from collections.abc import Sequence
from dataclasses import asdict, dataclass

PRODUCTION_ARM = "A3"
# The callset that a report is made of, as far as nobody has looked at it: the variants with the tier PASS, after the second look. An acceptance can rest on no other one.
FINAL_CALLSET = f"{PRODUCTION_ARM}.resolve_pass"


@dataclass(frozen=True)
class SequencedRun:
    """One flow cell, with the models in its read groups."""

    run_id: str
    basecall_model: str
    modified_base_model: str


@dataclass(frozen=True)
class Origin:
    """The reads of a benchmark campaign, and the pipeline that made calls from them. Scores of another origin cannot be compared or used in its place."""

    depth: float
    seed: int
    runs: Sequence[SequencedRun]
    pipeline: str
    science_profile_sha256: str
    campaign_sha256: str

    def __post_init__(self):
        if not (self.depth and self.runs and self.pipeline and self.science_profile_sha256 and self.campaign_sha256):
            raise ValueError("Origin needs a depth, a run, a pipeline version, and checksums of the campaign and science profile")

    @property
    def document(self):
        """The part of a scores document that says where its calls come from."""
        return asdict(self) | {"depth": float(self.depth)}
