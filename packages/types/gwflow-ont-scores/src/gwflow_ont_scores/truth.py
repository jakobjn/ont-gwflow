from dataclasses import dataclass, fields


@dataclass(frozen=True)
class TruthSet:
    """The variants of one genome that are known, and the regions where the truth is complete. Each file is a path or a Retained output."""

    genome: str
    version: str
    vcf: object
    tbi: object
    regions: object

    def __post_init__(self):
        for field in fields(self):
            if not getattr(self, field.name):
                raise ValueError(f"TruthSet needs {field.name}")
