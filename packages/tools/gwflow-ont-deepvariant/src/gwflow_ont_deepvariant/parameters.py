from dataclasses import dataclass

# The values of `--model_type` in DeepVariant 1.10.0.
MODELS = "WGS", "WES", "PACBIO", "ONT_R104", "HYBRID_PACBIO_ILLUMINA", "MASSEQ", "RNASEQ"


@dataclass(frozen=True)
class DeepVariantParameters:
    """`model` is the model type that fits the basecall model of the reads. The reference bundle pairs the two, so there is no default.

    `shards` is the largest number of jobs that share the reference.
    """

    model: str
    shards: int

    def __post_init__(self):
        if self.model not in MODELS:
            raise ValueError(f"model must be one of {', '.join(MODELS)}, not {self.model}")
        if type(self.shards) is not int or self.shards < 1:
            raise ValueError("shards must be a positive integer")
