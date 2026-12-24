from dataclasses import dataclass

from gwflow_ont_minigraph import GraphIndex


@dataclass(frozen=True)
class SvGraph:
    """An SV graph in rGFA format. The projection also needs its index, and the FASTA index of the reference."""

    gfa: object
    index: GraphIndex | None = None
    fai: object = None

    def __post_init__(self):
        if self.gfa in (None, ""):
            raise ValueError("SvGraph needs gfa")
