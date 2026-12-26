from dataclasses import dataclass, fields


@dataclass(frozen=True)
class IntegratedCallset:
    """The files of one sample. Each is a path or a Retained output. The Instance key also names the arm, as in S1.A3."""

    key: str
    vcf: object
    tbi: object
    findings: object
    unanswered: object
    unanswered_tbi: object
    callable: object
    callable_tbi: object
    genes: object

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"IntegratedCallset needs {field.name}")
