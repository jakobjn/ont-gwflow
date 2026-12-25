from dataclasses import dataclass, fields


@dataclass(frozen=True)
class QdnaseqParameters:
    """Which reads count, and what a call is. There are no defaults, because these belong to the science profile of a pipeline.

    Below `min_reads_per_bin`, nothing is assessed. `segment_alpha` and `segment_undo_sd` are the options `alpha` and `undo.SD` of `segmentBins`.
    A segment is a loss below `loss_below` copies and a gain above `gain_above` copies, where 2 is normal.
    """

    min_mapping_quality: int
    min_reads_per_bin: float
    segment_alpha: float
    segment_undo_sd: float
    loss_below: float
    gain_above: float

    def __post_init__(self):
        if any(type(getattr(self, field.name)) not in (int, float) for field in fields(self)):
            raise ValueError("The QDNAseq parameters must be numbers")
        if type(self.min_mapping_quality) is not int or not 0 <= self.min_mapping_quality <= 254:
            raise ValueError("min_mapping_quality must be a whole number from 0 to 254")
        if not 0 < self.min_reads_per_bin < float("inf") or not 0 < self.segment_alpha < 1 or not 0 <= self.segment_undo_sd < float("inf"):
            raise ValueError("min_reads_per_bin must be positive, segment_alpha between 0 and 1, and segment_undo_sd not negative")
        if not 0 < self.loss_below < 2 < self.gain_above < float("inf"):
            raise ValueError("loss_below must be between 0 and 2 copies, and gain_above must be more than 2")
