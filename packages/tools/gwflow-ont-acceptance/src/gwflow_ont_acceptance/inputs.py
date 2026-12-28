import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import date
from pathlib import Path

from gwflow_ont_release_manifest import content_sha256

from .parameters import read_document, repeated


@dataclass(frozen=True)
class Release:
    """The release to accept: its three names, the identity of its manifest, the basecall models that it accepts for patients, and the checksum of its science profile."""

    names: Mapping
    manifest_sha256: str
    basecall_models: Sequence[str]
    science_profile_sha256: str
    benchmark_version: str | None

    @classmethod
    def load(cls, path):
        manifest = read_manifest(path)
        return cls(manifest["release"], content_sha256(manifest), [models["basecall"] for models in manifest["reference_bundle"]["basecall_models"]],
                   manifest["profiles"]["science-profile"]["sha256"], manifest["packages"].get("gwflow-ont-benchmark", {}).get("version"))


def read_manifest(path):
    """The manifest of a release. Production checks all of it against its schema."""
    try:
        manifest = json.loads(Path(path).read_text())
        if manifest["schema_version"] == 1 and manifest["release"] and manifest["reference_bundle"]["basecall_models"] and manifest["profiles"]["science-profile"]["sha256"]:
            return manifest
    except (OSError, ValueError, KeyError, TypeError, RecursionError) as error:
        raise ValueError(f"{path} is not the manifest of a release: {error!r}") from error
    raise ValueError(f"{path} is not the manifest of a release")


@dataclass(frozen=True)
class Evidence:
    """What the validation of a release measured. `files` has the documents of scores, in the order of the document, and `campaigns` the campaign of each."""

    document: Mapping
    files: Sequence[Path]
    campaigns: Sequence[Path]

    @classmethod
    def load(cls, path):
        document = read_document(path, "evidence.schema.json")
        directory = Path(path).absolute().parent
        return cls(document, *([directory / scores[name] for scores in document["scores"]] for name in ("file", "campaign")))

    def __post_init__(self):
        date.fromisoformat(self.document["first_result_on"])
        if names := repeated([scores["file"] for scores in self.document["scores"]]):
            raise ValueError(f"The evidence names a file twice: {', '.join(names)}")
        if names := repeated([entry["class"] for entry in self.document["confirmed"]]):
            raise ValueError(f"The evidence has more than one entry for {', '.join(names)}. Give one entry with all variants of the class.")
