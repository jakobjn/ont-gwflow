from dataclasses import dataclass

PRESETS = ("lr:hq", "map-ont")


def _check(preset):
    if preset not in PRESETS:
        raise ValueError(f"preset must be one of {', '.join(PRESETS)}")


@dataclass(frozen=True)
class IndexParameters:
    """The preset fixes the k-mer and window sizes. Alignment must use the preset that the index was built with."""

    preset: str = "lr:hq"

    def __post_init__(self):
        _check(self.preset)


@dataclass(frozen=True)
class AlignParameters:
    """The preset has no default, because it belongs to the science profile of a pipeline."""

    preset: str

    def __post_init__(self):
        _check(self.preset)
