from dataclasses import dataclass


@dataclass(frozen=True)
class FamilyResult:
    """What the parents say about one sample. Each file is a path or a Retained output. The Instance key is that of the sample with the arm, as in S1.A3.

    `family` is always there. The others are missing together if no parent could be compared.
    """

    key: str
    family: object
    origins: object | None = None
    origins_tbi: object | None = None
    new_variants: object | None = None
    joint_calls: object | None = None

    def __post_init__(self):
        if not self.family:
            raise ValueError("FamilyResult needs family")
        files = self.origins, self.origins_tbi, self.new_variants, self.joint_calls
        if any(files) and not all(files):
            raise ValueError("FamilyResult needs all of origins, origins_tbi, new_variants, and joint_calls, or none of them")
