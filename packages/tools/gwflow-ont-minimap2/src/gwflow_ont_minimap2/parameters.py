from dataclasses import dataclass

PRESETS = ("lr:hq", "map-ont")


@dataclass(frozen=True)
class IndexParameters:
    """The preset fixes the k-mer and window sizes. Alignment must use the preset that the index was built with."""

    preset: str = "lr:hq"

    def __post_init__(self):
        if self.preset not in PRESETS:
            raise ValueError(f"preset must be one of {', '.join(PRESETS)}")
