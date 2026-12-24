"""Find read names that occur more than once, with little memory."""

import contextlib
import os
import zlib
from itertools import groupby

PARTS = 256


@contextlib.contextmanager
def name_writer(directory, file):
    """Yield a function that stores the read names of one file, numbered `file`, for `repeated_names`.

    Equal names always go to the same part. Several processes can write to the same directory.
    """
    with contextlib.ExitStack() as stack:
        parts = [stack.enter_context(open(directory / f"{part}.{os.getpid()}", "ab")) for part in range(PARTS)]
        yield lambda name: parts[zlib.crc32(name) % PARTS].write(b"%b\t%d\n" % (name, file))


def repeated_names(directory):
    """Return {(first file, later file): (number of shared names, one of them)}. A file can repeat its own names.

    Only one part is in memory at a time, which is 1/256 of all names.
    """
    shared = {}
    for part in range(PARTS):
        rows = []
        for path in directory.glob(f"{part}.*"):
            with path.open("rb") as lines:
                rows += (line.rsplit(b"\t", 1) for line in lines)
        rows = sorted((name, int(file)) for name, file in rows)
        for name, group in groupby(rows, key=lambda row: row[0]):
            first, *later = (file for _, file in group)
            for file in later:
                count, example = shared.get((first, file), (0, name))
                shared[first, file] = count + 1, example
    return shared
