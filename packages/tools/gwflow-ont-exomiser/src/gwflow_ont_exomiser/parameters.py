from collections.abc import Sequence
from dataclasses import dataclass

# REMM and CADD need files of their own.
PREDICTORS = "REVEL", "MVP", "ALPHA_MISSENSE", "SPLICE_AI", "POLYPHEN", "MUTATION_TASTER", "SIFT"


@dataclass(frozen=True)
class ExomiserParameters:
    """There are no defaults, because these values belong to the science profile of a pipeline.

    Each `..._share` is the largest share of the alleles for a way of inheritance: one variant on one copy, one variant on both copies, two different variants, and a variant of the mitochondria. Exomiser
    leaves out a gene that fits the symptoms with less than `min_gene_score`. `predictors` are the scores for the harm of a variant, and each has its own license.
    """

    dominant_share: float
    homozygous_share: float
    compound_share: float
    mitochondrial_share: float
    min_gene_score: float
    predictors: Sequence[str]

    def __post_init__(self):
        for name in ("dominant_share", "homozygous_share", "compound_share", "mitochondrial_share", "min_gene_score"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not 0 <= value <= 1:
                raise ValueError(f"{name} must be from 0 to 1")
        if isinstance(self.predictors, str) or not self.predictors or not {*self.predictors} <= {*PREDICTORS}:
            raise ValueError(f"predictors needs at least one of {', '.join(PREDICTORS)}")
        object.__setattr__(self, "predictors", tuple(self.predictors))
