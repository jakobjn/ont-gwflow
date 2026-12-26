from dataclasses import dataclass


@dataclass(frozen=True)
class AnnotationFiles:
    """The two files of one tool for one sample. Each is a path or a Retained output."""

    summary: object
    lines: object

    def __post_init__(self):
        if not self.summary or not self.lines:
            raise ValueError("AnnotationFiles needs a summary and lines")
