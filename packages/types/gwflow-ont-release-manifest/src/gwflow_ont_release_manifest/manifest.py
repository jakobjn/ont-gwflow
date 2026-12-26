"""What a release manifest looks like, and which content it has."""

import hashlib
import json
from importlib.resources import files

RELEASE_SCHEMA, ACCEPTANCE_SCHEMA = (json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text()) for name in ("release-manifest", "acceptance"))


def content_sha256(manifest):
    """Identify the content of a release manifest, whatever its layout and the order of its names. The acceptance record is not a part of it."""
    content = {name: value for name, value in manifest.items() if name != "acceptance"}
    return hashlib.sha256(json.dumps(content, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
