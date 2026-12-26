"""What both programs of this package need. A Task puts this text behind that of `ModuleResult` and in front of each program, so it uses only the standard library."""

import json
import subprocess
import sys
from contextlib import contextmanager

REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip


class Refused(Exception):
    pass


def run(main):
    try:
        main(json.loads(sys.argv[1]))
    except Refused as reason:
        print(reason)
        sys.exit(REFUSED)


@contextmanager
def decompressed(path, **options):
    """The lines of a compressed file. A damaged one is an error, and never a shorter file."""
    with open(path, "rb") as file:
        file.seek(-min(len(END_MARKER), file.seek(0, 2)), 2)
        if file.read() != END_MARKER:
            raise Refused(f"{path} is incomplete: it has no end marker")
    with subprocess.Popen(["bgzip", "--decompress", "--stdout", path], stdout=subprocess.PIPE, **options) as process:
        yield process.stdout
        for _ in process.stdout:  # A reader that needs only the start must not look like a damaged file.
            pass
    if process.returncode:
        raise Refused(f"{path} cannot be read to its end")


@contextmanager
def compressed(path):
    """Write text through bgzip."""
    with open(path, "wb") as output, subprocess.Popen(["bgzip", "--stdout"], stdin=subprocess.PIPE, stdout=output, text=True) as process:
        yield process.stdin
    if process.returncode:
        raise RuntimeError(f"bgzip could not write {path}")
