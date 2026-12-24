import hashlib
import json
from pathlib import Path

from gwflow_ont_reference_bundle import BundleError, ReferenceBundle


def load_bundle(manifest, *, checksums=True):
    """Read a bundle, and refuse it if its files do not match the manifest.

    Reading every file takes minutes for a full-size bundle. A workflow entry file, which gwflow loads for
    every command, can pass `checksums=False` to check only that each file exists and has the right size.
    Check the bundle with checksums once before that.
    """
    manifest = Path(manifest).resolve()
    try:
        document = json.loads(manifest.read_text())
    except (OSError, ValueError) as error:
        raise BundleError(manifest, [str(error)]) from error
    bundle = ReferenceBundle.from_document(document, manifest.parent)
    if problems := [f"{name}: {problem}" for name, file in bundle.files.items()
                    if (problem := file_problem(file, checksums))]:
        raise BundleError(manifest, problems)
    return bundle


def file_problem(file, checksums):
    if not file.path.is_file():
        return f"{file.path} is missing"
    if (size := file.path.stat().st_size) != file.size:
        return f"{file.path} has {size} bytes, not {file.size}"
    if checksums:
        with file.path.open("rb") as stream:
            if (found := hashlib.file_digest(stream, "sha256").hexdigest()) != file.sha256:
                return f"{file.path} has the SHA-256 {found}, not {file.sha256}"
    return None
