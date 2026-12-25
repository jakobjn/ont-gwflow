from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SourceFile:
    """A published file, identified by its checksum. A URL and a copy on disk are two ways to get the same file."""

    checksum: str
    url: str | None = None
    # A download made earlier, for nodes without internet access. It is used instead of the URL.
    copy: str | Path | None = None
    # The file that names the URL. gwflow needs a file for every input, and a URL is not one.
    listed_in: str | Path | None = None

    def __post_init__(self):
        if not self.copy and not (self.url and self.listed_in):
            raise ValueError("Provide a copy of the source file, or its URL and the file that lists it")


@dataclass(frozen=True)
class SampledFile:
    """A file that names its samples: an rGFA graph, a VCF, or a table with a sample and a contig in each line."""

    file: object
    format: str

    def __post_init__(self):
        if self.format not in ("gfa", "vcf", "table"):
            raise ValueError("format must be gfa, vcf, or table")


@dataclass(frozen=True)
class DepthRegions:
    """BED files by name, plain or compressed: where windows may lie, and what they must not touch. `fai` is the index of the reference."""

    included: Mapping[str, object]
    excluded: Mapping[str, object]
    fai: object

    def __post_init__(self):
        if not self.included or not self.fai:
            raise ValueError("DepthRegions needs a file with regions, and the index of the reference")
        if both := self.included.keys() & self.excluded.keys():
            raise ValueError(f"{', '.join(sorted(both))} cannot be both included and excluded")


@dataclass(frozen=True)
class BundledFile:
    """A file for the bundle manifest. Its fields are those of the published schema, except for `file` and `versions`.

    `path` leads from the directory of the manifest to the file. A fetched file has a `source`. A built file has
    `built_by`, without the version, and the retained `versions` of the Task that built it.
    """

    file: object
    path: str
    source: Mapping | None = None
    built_by: Mapping | None = None
    versions: object = None

    def __post_init__(self):
        if bool(self.source) == bool(self.built_by) or bool(self.built_by) != (self.versions is not None):
            raise ValueError("Provide either a source, or built_by with versions")

    @property
    def entry(self):
        """The part of the manifest entry that is known before the job runs."""
        origin = {"source": dict(self.source)} if self.source else {"built_by": dict(self.built_by)}
        return {"path": self.path} | origin
