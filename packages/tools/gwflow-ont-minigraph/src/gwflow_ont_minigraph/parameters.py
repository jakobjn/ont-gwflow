from dataclasses import dataclass

PRESETS = ("lr",)


@dataclass(frozen=True)
class AlignParameters:
    """The preset has no default, because it belongs to the science profile of a pipeline. `lr` is minigraph's only one for long reads."""

    preset: str

    def __post_init__(self):
        if self.preset not in PRESETS:
            raise ValueError(f"preset must be one of {', '.join(PRESETS)}")


@dataclass(frozen=True)
class IndexParameters:
    """What the graph puts before the names of the reference contigs, such as `GRCh38#0#`. It can be empty."""

    contig_prefix: str

    def __post_init__(self):
        if not isinstance(self.contig_prefix, str):
            raise TypeError("contig_prefix must be text")
