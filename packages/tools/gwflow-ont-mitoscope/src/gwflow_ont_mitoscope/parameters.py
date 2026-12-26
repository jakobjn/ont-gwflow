from dataclasses import dataclass, fields


@dataclass(frozen=True)
class MitoscopeParameters:
    """What counts as a mitochondrial read, and what as a variant. There are no defaults, because these values belong to the science profile of a pipeline.

    A read needs `min_kmers` k-mers of the mitochondrial genome. It counts as a copy in the nucleus if more than `max_unaligned` of its bases do not
    align, or if more than the share `max_methylated` of its CpG sites is methylated. Baldur then uses alignments and bases with at least
    `min_mapping_quality` and `min_base_quality`, and takes no quality of an indel for higher than `max_indel_quality`. A deletion from
    `min_deletion_length` bases is a large one. An indel or a deletion needs the share `min_indel_share`, and a change of a base `min_snv_share`, with a warning
    below `sure_snv_share`. An indel next to `homopolymer_length` equal bases gets a warning too.

    The module judges nothing if a position has fewer than `min_depth` reads. It reports what is in at least `min_reported_share` of the molecules.
    """

    min_kmers: int
    max_unaligned: int
    max_methylated: float
    min_mapping_quality: int
    min_base_quality: int
    max_indel_quality: int
    min_deletion_length: int
    min_indel_share: float
    min_snv_share: float
    sure_snv_share: float
    homopolymer_length: int
    min_depth: int
    min_reported_share: float

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if type(value) is not field.type:
                raise ValueError(f"{field.name} must be of the type {field.type.__name__}, not {value!r}")
            if value <= 0 or field.type is float and value > 1:
                raise ValueError(f"{field.name} must be positive, and a share at most 1, not {value}")
