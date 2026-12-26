from dataclasses import dataclass

GENES = "RefSeq", "ENSEMBL"


@dataclass(frozen=True)
class AnnotsvParameters:
    """There are no defaults, because these values belong to the science profile of a pipeline.

    `genes` says whose transcripts AnnotSV counts. A variant counts as harmless for AnnotSV if it lies in one that more than `benign_share` of the alleles of a collection have.
    """

    genes: str
    benign_share: float

    def __post_init__(self):
        if self.genes not in GENES:
            raise ValueError(f"genes must be one of {', '.join(GENES)}")
        if type(self.benign_share) not in (int, float) or not 0.001 <= self.benign_share <= 0.1:
            raise ValueError("AnnotSV needs a benign_share from 0.001 to 0.1")
