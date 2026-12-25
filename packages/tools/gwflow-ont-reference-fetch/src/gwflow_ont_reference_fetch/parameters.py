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


@dataclass(frozen=True)
class WindowParameters:
    """The largest and the smallest number of bases in a window for measuring the depth.

    The smallest is at most half of the largest. So a stretch that is too long for one window always gives windows that are long enough.
    """

    window_size: int
    min_window_size: int

    def __post_init__(self):
        if any(type(value) is not int for value in (self.window_size, self.min_window_size)) or not 0 < 2 * self.min_window_size <= self.window_size:
            raise ValueError("window_size and min_window_size must be positive integers, and min_window_size at most half of window_size")
