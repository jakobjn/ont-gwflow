import json
import os
from collections.abc import Mapping
from dataclasses import dataclass, field
from importlib.resources import files
from pathlib import Path

from .schema import schema_problems

BUNDLE_SCHEMA = json.loads(files(__package__).joinpath("reference-bundle.schema.json").read_text())


class BundleError(ValueError):
    """A bundle that must not be used, with every reason."""

    def __init__(self, subject, problems):
        super().__init__("\n  ".join([f"{subject} is refused:", *problems]))


@dataclass(frozen=True)
class BundleFile:
    """A file of the bundle. A published file has a `source`, and a file that the reference pipeline built has its `parameters`."""

    path: Path
    size: int
    sha256: str
    parameters: Mapping[str, object] = field(default_factory=dict)
    source: Mapping[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class BasecallModel:
    """An accepted pair of basecall and modified-base models, and the model that each caller uses for its reads."""

    basecall: str
    modified: str
    caller_models: Mapping[str, str]


@dataclass(frozen=True)
class ReferenceBundle:
    release: str
    files: Mapping[str, BundleFile]
    basecall_models: tuple[BasecallModel, ...]

    @classmethod
    def from_document(cls, document, directory):
        """Read a manifest document. `directory` is the resolved directory that holds the manifest."""
        found = schema_problems(document, BUNDLE_SCHEMA)
        files = {}
        if not found:
            for name, entry in document["files"].items():
                path = Path(os.path.normpath(Path(directory, entry["path"])))
                built_by = entry.get("built_by", {})
                files[name] = BundleFile(path, entry["size"], entry["sha256"], built_by.get("parameters", {}),
                                         entry.get("source", {}))
                found += [f"document.files.{name}: is built from {origin}, which is not in the bundle"
                          for origin in built_by.get("from", ()) if origin not in document["files"]]
        if found:
            raise BundleError(f"The manifest in {directory}", found)
        models = tuple(BasecallModel(**model) for model in document["basecall_models"])
        return cls(document["release"], files, models)

    def path(self, name):
        """The absolute path of a file that a Task needs, such as `fasta`."""
        if name not in self.files:
            raise BundleError(f"The bundle {self.release}", [f"it has no {name}, only {', '.join(self.files)}"])
        return self.files[name].path
