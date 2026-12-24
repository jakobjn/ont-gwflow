from dataclasses import dataclass, fields


@dataclass(frozen=True)
class GraphIndex:
    """What `minigraph_index` made of an SV graph. Each file is a path or a Retained output."""

    xg: object
    segments: object
    contigs: object

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"GraphIndex needs {field.name}")
