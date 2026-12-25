"""Compare two release manifests, and name the benchmark stages that the changes affect."""

import json
import re
import tomllib
from dataclasses import dataclass, field
from fnmatch import fnmatchcase
from pathlib import Path

from installed import PROFILE
from workspace import STAGES

TABLE = Path(__file__).with_name("benchmark-stages.toml")
EVERYTHING, NOTHING = STAGES[0], "none"
ORDER = *STAGES, NOTHING
SECTIONS = "Packages", "Images", "Tools", "Engine", "Locks", "Environment", "Science profile", "Reference bundle", "Unknown"


@dataclass
class Item:
    """One part of a release."""
    stage: str  # The first benchmark stage that it affects
    content: dict  # What can change a result
    labels: dict = field(default_factory=dict)  # What names or describes the content
    build: list = field(default_factory=list)  # What differs whenever the same source is built again

    def fields(self):
        return {name: value for name, value in (self.content | self.labels).items() if value is not None}


class Release:
    """The parts of a release manifest, by section and name."""

    def __init__(self, path):
        self.items = {}
        self.table = tomllib.loads(TABLE.read_text())
        self.unknown = set()
        try:
            manifest = json.loads(path.read_text())
            if manifest.pop("schema_version") != 1:
                raise ValueError("schema_version must be 1")
            manifest.pop("acceptance", None)
            names, commit = manifest.pop("release"), manifest.pop("source")["commit"]
            self.title = (f"pipeline {names['pipeline']}, science profile {names['science_profile']}, "
                          f"reference bundle {names['reference_bundle']}, commit {commit[:12]}")
            self.packages = {name: dict(package) for name, package in manifest["packages"].items()}
            self.collect(manifest)
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
            raise ValueError(f"{path} is not a release manifest: {error!r}") from error

    def collect(self, manifest):
        """Take every part that is known out of the manifest. The rest is unknown, so it affects everything."""
        for name, record in manifest["packages"].items():
            self.items["Packages", name] = Item(
                self.stage_or_everything(name, self.package_stage(name)), {"code": record.pop("code_sha256")},
                {key: record.pop(key, None) for key in ("version", "build", "requires", "benchmark_stage")}, [record.pop("conda_sha256")])
        for name, record in manifest["images"].items():
            stage = self.stage_or_everything(name, self.package_stage(name))
            self.items["Images", name] = Item(stage, {"fingerprint": record.pop("fingerprint"), "bases": sorted(record.pop("bases"))},
                                              build=[record.pop("sif_sha256"), record.pop("apptainer")])
            for tool, version in record.pop("tools").items():
                self.items["Tools", f"{name}: {tool}"] = Item(stage, {"": version})
            for lock, digest in record.pop("locks").items():
                self.items["Locks", f"{name}: {lock}"] = Item(stage, {"": digest})
        for name, version in manifest.pop("engine").items():
            self.items["Engine", name] = Item(EVERYTHING, version if isinstance(version, dict) else {"": version})
        environment = manifest["environment"]
        self.items["Locks", "conda-linux-64.lock"] = Item(EVERYTHING, {"": environment.pop("lock_sha256")})
        for name, package in environment.pop("packages").items():
            self.items["Environment", name] = Item(EVERYTHING, package)
        profile = manifest["profiles"][PROFILE]
        self.items["Science profile", f"{PROFILE}.toml"] = Item(NOTHING, {}, {"version": profile.pop("version"), "text": profile.pop("sha256")})
        for name, record in profile.pop("values").items():
            self.items["Science profile", name] = Item(self.stage_or_everything(name, self.listed_stage(PROFILE, name)), {"": record.pop("value")}, record)
        bundle = manifest["reference_bundle"]
        self.items["Reference bundle", "release"] = Item(NOTHING, {}, {"": bundle.pop("release")})
        for name, record in bundle.pop("files").items():
            self.items["Reference bundle", name] = Item(self.stage_or_everything(name, self.listed_stage("reference-bundle", name)), {"content": record.pop("sha256")}, record)
        for model in bundle.pop("basecall_models"):
            name = f"basecall model {model.pop('basecall')} with {model.pop('modified')}"
            self.items["Reference bundle", name] = Item(EVERYTHING, model)
        for name, value in flat(manifest):
            self.items["Unknown", name] = Item(EVERYTHING, {"": value})

    def package_stage(self, name):
        """The stage in the recipe of a package, or else the earliest one of the packages that use it, or None if nobody knows."""
        stated = self.packages[name].get("benchmark_stage")
        if stated in STAGES:
            return stated
        if stated not in (NOTHING, None):
            raise ValueError(f"{name} has the unknown benchmark stage {stated}")
        users = [self.package_stage(user) for user, package in self.packages.items() if name in package["requires"]]
        if None in users:
            return None
        if affected := [stage for stage in users if stage != NOTHING]:
            return earliest(affected)
        return stated

    def listed_stage(self, table, name):
        """The stage of the longest pattern in the table that fits a name, or None."""
        patterns = [pattern for pattern in self.table[table] if fnmatchcase(name, pattern)]
        return self.table[table][max(patterns, key=len)] if patterns else None

    def stage_or_everything(self, name, stage):
        """Without a known stage, a part affects everything, and the comparison says so."""
        if stage is None:
            self.unknown.add(name)
            return EVERYTHING
        return stage


def compare(old_path, new_path):
    """Yield the lines that say what changed between two releases."""
    old, new = Release(old_path), Release(new_path)
    yield f"Old: {old.title}"
    yield f"New: {new.title}"
    yield ""
    names = sorted(old.items | new.items, key=lambda item: (SECTIONS.index(item[0]), item[1]))
    changed, affecting, stages = False, set(), {NOTHING}
    for section in SECTIONS:
        changes = [(name, *change) for part, name in names if part == section
                   and (change := describe(old.items.get((part, name)), new.items.get((part, name))))]
        if not changes:
            continue
        yield section
        for name, kind, text, stage in changes:
            changed = True
            stages.add(stage)
            effect = "none"
            if stage != NOTHING:
                affecting.add(name)
                effect = f"from {stage}"
            yield f"  {kind} {name}: {text}; {effect}"
        yield ""
    if rebuilt := [name for name in names if built_again(old.items.get(name), new.items.get(name))]:
        texts = (f"the image of {name}" if section == "Images" else name for section, name in rebuilt)
        yield f"Built again from the same source: {', '.join(texts)}"
    if unknown := sorted((old.unknown | new.unknown) & affecting):
        yield f"No known benchmark stage, so every stage counts: {', '.join(unknown)}"
    if changed:
        yield f"Benchmark stages to repeat: {', '.join(ORDER[ORDER.index(earliest(stages)):-1]) or NOTHING}"
    else:
        yield "The releases have the same content."


def describe(old, new):
    """The kind of a change, what changed, and the first stage that it affects."""
    if not old or not new:
        kind, item = ("removed", old) if old else ("added", new)
        return kind, ", ".join(shown(name, value) for name, value in item.fields().items()), item.stage
    before, after = old.fields(), new.fields()
    names = [name for name in before | after if before.get(name) != after.get(name)]
    if not names:
        return None
    stage = NOTHING if old.content == new.content else earliest([old.stage, new.stage])
    return "changed", ", ".join(shown(name, before.get(name), after.get(name)) for name in names), stage


def built_again(old, new):
    return old and new and old.fields() == new.fields() and old.build != new.build


def shown(name, *values):
    """A field with one value, or with the old and the new one. Twelve characters are enough to see a digest."""
    texts = " -> ".join(value if isinstance(value, str) else json.dumps(value) for value in values)
    return f"{name} {re.sub('([0-9a-f]{12})[0-9a-f]{52}', r'\1', texts)}".strip()


def earliest(stages):
    return min(stages, key=ORDER.index)


def flat(value, *path):
    """Yield the path and the value of everything in a nested table."""
    if isinstance(value, dict):
        for key, inner in value.items():
            yield from flat(inner, *path, key)
    else:
        yield ".".join(path), value
