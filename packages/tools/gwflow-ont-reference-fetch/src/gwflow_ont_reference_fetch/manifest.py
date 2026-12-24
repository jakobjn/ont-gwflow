"""Write the bundle manifest: the given document, completed with the size and SHA-256 of every file."""

import hashlib
import json
import platform
import sys
from pathlib import Path

manifest = json.loads(sys.argv[1])
version_paths = json.loads(sys.argv[2])
for name, entry in manifest["files"].items():
    path = Path("files", name)
    with path.open("rb") as stream:
        entry |= {"size": path.stat().st_size, "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}
    if name in version_paths:
        # The version that the tool itself reported when it built the file.
        tool = entry["built_by"]
        tool["version"] = json.loads(Path(version_paths[name]).read_text())[tool["tool"]]
Path("bundle.json").write_text(json.dumps(manifest, indent=2) + "\n")
Path("versions.json").write_text(json.dumps({"python": platform.python_version()}) + "\n")
