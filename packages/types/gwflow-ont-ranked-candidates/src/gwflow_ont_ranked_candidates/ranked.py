from dataclasses import dataclass, fields


@dataclass(frozen=True)
class RankedCandidates:
    """The files of one sample. Each is a path or a Retained output. The Instance key also names the arm, as in S1.A3."""

    key: str
    candidates: object
    ranking: object
    variants: object
    variants_tbi: object

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"RankedCandidates needs {field.name}")
