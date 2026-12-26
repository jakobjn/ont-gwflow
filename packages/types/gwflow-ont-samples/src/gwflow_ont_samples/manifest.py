"""The run manifest: samples, families, sequencing runs, delivered files, and referral data."""

import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from importlib.resources import files

from .schema import schema_problems

SCHEMA = json.loads(files(__package__).joinpath("run-manifest.schema.json").read_text())


class ManifestError(ValueError):
    """The manifest breaks its schema, or its parts contradict each other."""

    def __init__(self, problems):
        super().__init__("\n".join(problems))
        self.problems = problems


@dataclass(frozen=True)
class DeliveredFile:
    path: str
    format: str
    sha256: str


@dataclass(frozen=True)
class Records:
    """What `validate` found in the files of a run. The digest does not depend on their format."""

    count: int
    bases: int
    digest: str


@dataclass(frozen=True)
class Run:
    key: str
    run_id: str
    sequencer_software: str
    basecall_model: str
    modified_base_model: str
    files: tuple[DeliveredFile, ...]
    records: Records | None = None

    @classmethod
    def from_json(cls, document):
        """Build the record from an entry that follows the schema."""
        records = document.get("records")
        return cls(**document | {
            "files": tuple(DeliveredFile(**file) for file in document["files"]),
            "records": Records(**records) if records else None,
        })

    @property
    def models(self):
        """The basecall and the modified-base model."""
        return self.basecall_model, self.modified_base_model

    @property
    def identity(self):
        """The identity of the run's Logical input. It stays the same when the run is delivered in another format."""
        if self.records is None:
            raise ValueError(f"Run {self.run_id} has not been validated")
        return {"run_id": self.run_id, "basecall_model": self.basecall_model,
                "modified_base_model": self.modified_base_model, "records": asdict(self.records)}


@dataclass(frozen=True)
class Consent:
    secondary_findings: bool
    reanalysis: bool
    data_reuse: bool


@dataclass(frozen=True)
class Referral:
    specimen_type: str
    hpo_terms: tuple[str, ...]
    gene_panel: str | None
    consent: Consent


@dataclass(frozen=True)
class Sample:
    key: str
    sample_id: str
    referral: Referral
    runs: tuple[Run, ...]
    closed: bool = False

    @classmethod
    def from_json(cls, document):
        """Build the record from an entry that follows the schema."""
        referral = document["referral"]
        return cls(**document | {
            "runs": tuple(map(Run.from_json, document["runs"])),
            "referral": Referral(**referral | {"hpo_terms": tuple(referral["hpo_terms"]),
                                               "consent": Consent(**referral["consent"])}),
        })

    def run_key(self, run):
        """The Instance key of a Task that works on one run."""
        return f"{self.key}.{run.key}"


@dataclass(frozen=True)
class Family:
    key: str
    proband: str
    mother: str | None = None
    father: str | None = None


@dataclass(frozen=True)
class RunManifest:
    samples: tuple[Sample, ...]
    families: tuple[Family, ...] = ()

    @classmethod
    def from_json(cls, document):
        """Build the records, or raise ManifestError with every problem."""
        if problems := manifest_problems(document):
            raise ManifestError(problems)
        return cls(tuple(map(Sample.from_json, document["samples"])),
                   tuple(Family(**family) for family in document.get("families", ())))

    def to_json(self):
        document = asdict(self)
        for sample in document["samples"]:
            for run in sample["runs"]:
                if run["records"] is None:
                    del run["records"]
        return {"schema_version": SCHEMA["properties"]["schema_version"]["const"]} | document

    @property
    def open_samples(self):
        return tuple(sample for sample in self.samples if not sample.closed)


def manifest_problems(document):
    """Return one line for each problem that can be seen without opening a delivered file."""
    return schema_problems(document, SCHEMA) + list(_contradictions(document))


def members(parent, name):
    """The objects in a list of a document, which may break the schema."""
    value = parent.get(name) if isinstance(parent, dict) else None
    return [item for item in value if isinstance(item, dict)] if isinstance(value, list) else []


def _contradictions(document):
    samples, families = members(document, "samples"), members(document, "families")
    runs = [run for sample in samples for run in members(sample, "runs")]
    yield from _repeated("sample key", samples, "key")
    yield from _repeated("sample ID", samples, "sample_id")
    yield from _repeated("family key", families, "key")
    yield from _repeated("run ID", runs, "run_id")
    yield from _repeated("file path", [file for run in runs for file in members(run, "files")], "path")
    for sample in samples:
        name, own_runs = sample.get("key"), members(sample, "runs")
        yield from _repeated(f"run key of sample {name}", own_runs, "key")
        models = {json.dumps([run.get("basecall_model"), run.get("modified_base_model")]) for run in own_runs}
        if len(models) > 1:
            yield f"Sample {name} has runs with different basecall or modified-base models: {', '.join(sorted(models))}"
    keys = [sample.get("key") for sample in samples]
    for family in families:
        name = family.get("key")
        named = [family.get(role) for role in ("proband", "mother", "father") if family.get(role) is not None]
        if len(named) < 2:
            yield f"Family {name} needs a proband and at least one parent"
        yield from (f"Family {name} names {key}, which is not the key of a sample" for key in named if key not in keys)
        yield from (f"Family {name} names {key} twice" for key in {key for key in named if named.count(key) > 1})
    places = {role: _families_by_member(families, role) for role in ("proband", "mother", "father")}
    yield from (f"Sample {key} is the proband of {len(names)} families: {', '.join(names)}" for key, names in places["proband"].items() if len(names) > 1)
    yield from (f"Sample {key} is a mother in one family and a father in another one: {', '.join(places['mother'][key] + places['father'][key])}"
                for key in places["mother"].keys() & places["father"].keys())


def _families_by_member(families, role):
    """The keys of the families in which each sample has this role."""
    found = defaultdict(list)
    for family in families:
        if isinstance(key := family.get(role), str):
            found[key].append(str(family.get("key")))
    return found


def _repeated(what, items, field):
    values = Counter(value for item in items if isinstance(value := item.get(field), str))
    return [f"The {what} {value} is used {count} times" for value, count in values.items() if count > 1]
