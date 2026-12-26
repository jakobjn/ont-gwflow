"""Write files with referral data, which other users must never be able to read."""

import json
import os
import uuid


def write(path, document):
    """Replace the file in one step, so that an interrupted command leaves no partial file."""
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    try:
        with open(temporary, "x", opener=closed_to_others) as stream:
            stream.write(json.dumps(document, indent=2, ensure_ascii=False) + "\n")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def closed_to_others(name, flags):
    """Create a file for its owner, and for the group if the umask allows it."""
    return os.open(name, flags, 0o660)
