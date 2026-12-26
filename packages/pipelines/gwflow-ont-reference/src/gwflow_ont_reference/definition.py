import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path, PurePath

from gwflow_ont_minimap2 import INDEX_FILES, PRESETS
from gwflow_ont_reference_bundle import BUNDLE_SCHEMA, BundleError, schema_problems

from . import depth_windows, leave_one_out, locityper, minigraph, svanna, vg

BUNDLE = BUNDLE_SCHEMA["properties"]
SOURCE = BUNDLE["files"]["additionalProperties"]["properties"]["source"]
# A definition holds what the manifest will state about each source, and how to turn the source into that file.
SCHEMA = {
    "type": "object",
    "required": ["schema_version", "release", "sources", "minimap2", "basecall_models"],
    "additionalProperties": False,
    "properties": {
        "schema_version": {"const": 1},
        "release": BUNDLE["release"],
        "sources": {
            "type": "object",
            "required": ["fasta"],
            "propertyNames": BUNDLE["files"]["propertyNames"],
            "additionalProperties": SOURCE | {
                "required": ["file", *SOURCE["required"]],
                "properties": SOURCE["properties"] | {
                    "file": {"type": "string", "pattern": "^[A-Za-z0-9][A-Za-z0-9_.-]*$", "description": "a file name"},
                    "decompress": {"type": "boolean"},
                },
            },
        },
        "minimap2": {
            "type": "object",
            "required": ["preset"],
            "additionalProperties": False,
            "properties": {"preset": {"type": "string", "pattern": f"^({'|'.join(PRESETS)})$",
                                      "description": f"one of {', '.join(PRESETS)}"}},
        },
        "minigraph": minigraph.SECTION,
        "leave_one_out": leave_one_out.SECTION,
        "depth_windows": depth_windows.SECTION,
        "basecall_models": BUNDLE["basecall_models"],
    },
}


@dataclass(frozen=True)
class Source:
    """A published file. `file` is its name in the downloads directory, and `filename` its name in the bundle."""

    file: str
    decompress: bool
    record: Mapping[str, str]

    @property
    def filename(self):
        return PurePath(self.file).stem if self.decompress else self.file

    @property
    def problem(self):
        if not self.record.keys() & {"url", "note"}:
            return "needs a url, or a note that says where the file comes from"
        if "clinical_use" in self.record and "note" not in self.record:
            return "clinical_use needs a note that says why"
        if self.decompress and PurePath(self.file).suffix not in (".gz", ".bgz"):
            return f"cannot decompress {self.file}, because it does not end in .gz or .bgz"
        return None


@dataclass(frozen=True)
class Definition:
    """What one reference release contains, as `reference.json` in the run directory states it."""

    path: Path
    release: str
    sources: Mapping[str, Source]
    minimap2: Mapping[str, str]
    basecall_models: Sequence[Mapping]
    minigraph: Mapping[str, str] | None = None
    leave_one_out: Mapping[str, Sequence[str]] | None = None
    depth_windows: Mapping[str, object] | None = None

    def download_path(self, source):
        """Where a file goes that is downloaded before the run."""
        return self.path.parent / "downloads" / source.file

    def build_key(self, package, parameters, *names, label=None):
        """Name what a package builds from sources: the first source, or a label, and a digest of everything that decides the result.

        Releases therefore share a build that would be the same, and otherwise do not replace the files of each other.
        """
        checksums = [self.sources[name].record["checksum"] for name in names]
        recipe = json.dumps([package, version(package), parameters, checksums], sort_keys=True)
        return f"{label or names[0]}.{hashlib.sha256(recipe.encode()).hexdigest()[:8]}"


def load_definition(path):
    """Read and check a definition. Report every problem at once."""
    path = Path(path).resolve()
    try:
        document = json.loads(path.read_text())
    except (OSError, ValueError) as error:
        raise BundleError(path, [str(error)]) from error
    if problems := schema_problems(document, SCHEMA):
        raise BundleError(path, problems)
    sources = {name: Source(entry["file"], entry.get("decompress", False),
                            {key: value for key, value in entry.items() if key not in ("file", "decompress")})
               for name, entry in document["sources"].items()}
    problems = [f"sources.{name}: {source.problem}" for name, source in sources.items() if source.problem]
    built = {*INDEX_FILES, locityper.KMERS, depth_windows.BUILT, svanna.BUILT}
    for prefix in leave_one_out.PREFIXES:
        built |= {prefix + name for name in (*minigraph.BUILT, *vg.BUILT, *locityper.BUILT)}
    problems += [f"sources.{name}: the pipeline builds this file itself" for name in sorted(sources.keys() & built)]
    for part, present, source in (("minigraph", "minigraph" in document, minigraph.GFA),
                                  (f"sources.{locityper.LOCI}", locityper.LOCI in sources, locityper.VCF)):
        needed = [prefix + source for prefix in leave_one_out.PREFIXES]
        if present and not sources.keys() & set(needed):
            problems.append(f"{part}: needs the source {' or '.join(needed)}")
    problems += leave_one_out.problems(sources, document.get("leave_one_out"))
    problems += svanna.problems(sources)
    problems += depth_windows.problems(sources, document.get("depth_windows"))
    if PurePath(sources["fasta"].filename).suffix in (".gz", ".bgz"):
        problems.append("sources.fasta: needs decompress, because the callers read an uncompressed reference")
    if problems:
        raise BundleError(path, problems)
    return Definition(path, document["release"], sources, document["minimap2"], document["basecall_models"],
                      document.get("minigraph"), document.get("leave_one_out"), document.get("depth_windows"))
