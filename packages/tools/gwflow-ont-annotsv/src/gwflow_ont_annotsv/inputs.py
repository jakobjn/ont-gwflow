from dataclasses import dataclass


@dataclass(frozen=True)
class Annotations:
    """The archive of AnnotSV with its human annotations, as published: Annotations_Human_VERSION.tar.gz."""

    archive: object

    def __post_init__(self):
        if not self.archive:
            raise ValueError("Annotations needs the archive")
