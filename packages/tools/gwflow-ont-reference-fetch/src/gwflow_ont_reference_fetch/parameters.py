from dataclasses import dataclass
from pathlib import PurePath


@dataclass(frozen=True)
class FetchParameters:
    """The name of the retained file, and whether to decompress the gzip or bgzip source."""

    filename: str
    decompress: bool = False

    def __post_init__(self):
        if self.filename in ("", "versions.json") or PurePath(self.filename).name != self.filename:
            raise ValueError(f"{self.filename!r} is not a usable file name")
        if type(self.decompress) is not bool:
            raise ValueError("decompress must be true or false")
