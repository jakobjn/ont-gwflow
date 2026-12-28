"""The campaign manifest: which genomes are scored, for what, and at which depth."""

import hashlib
import json
import math
import re
from collections import Counter
from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path

from gwflow_ont_samples import PUBLIC_RUNS, Run, schema_problems
from gwflow_ont_scores import PRODUCTION_ARM, purpose_problem

from .models import model_problems

GENOME_NAME = re.compile(r"HG00[1-7](?![0-9])", re.IGNORECASE)
CAMPAIGN_SCHEMA = json.loads(files(__package__).joinpath("campaign.schema.json").read_text())


class CampaignError(ValueError):
    """A campaign that must not run, with every reason."""

    def __init__(self, problems):
        super().__init__("\n".join(problems))
        self.problems = problems


@dataclass(frozen=True)
class SourceRun:
    """The reads of one flow cell: a published alignment with its checksum, or the delivery of a sequencer.

    The models are those in the read groups, and None before `validate`.
    """

    key: str
    run_id: str
    models: tuple[str | None, str | None]
    path: str | None = None
    checksum: str | None = None
    delivery: Run | None = None

    @classmethod
    def from_json(cls, document):
        models = document.get("basecall_model"), document.get("modified_base_model")
        if "files" not in document:
            return cls(document["key"], document["run_id"], models, document["path"], document["checksum"])
        # A campaign does not ask for the version of the sequencer's software, and nothing in a Task reads it.
        delivery = Run.from_json({name: value for name, value in document.items() if name != "sample_id"} | {
            "basecall_model": models[0], "modified_base_model": models[1], "sequencer_software": "not stated"})
        return cls(document["key"], document["run_id"], models, delivery=delivery)

    @property
    def checked(self):
        """Whether `validate` has seen the files."""
        return None not in self.models and (self.delivery is None or self.delivery.records is not None)


@dataclass(frozen=True)
class Genome:
    key: str
    runs: tuple[SourceRun, ...]

    @property
    def models(self):
        """The pair of models, which is the same for all runs."""
        return self.runs[0].models


@dataclass(frozen=True)
class Campaign:
    purpose: str
    depth: float
    seed: int
    arms: tuple[str, ...]
    genomes: tuple[Genome, ...]
    sha256: str


def load_campaign(path):
    """Load the manifest that `validate` wrote. gwflow does this on every command, so it opens no reads."""
    document, checksum = checked_campaign(path)
    genomes = tuple(Genome(genome["key"], tuple(map(SourceRun.from_json, genome["runs"]))) for genome in document["genomes"])
    if unread := [f"{genome.key}.{run.key}" for genome in genomes for run in genome.runs if not run.checked]:
        raise CampaignError([f"{', '.join(unread)}: not checked yet. Run `gwflow-ont-benchmark validate`"])
    if problems := [problem for genome in genomes for problem in model_problems(genome.key, {run.models for run in genome.runs})]:
        raise CampaignError(problems)
    return Campaign(document["purpose"], document["depth"], document["seed"], tuple(campaign_arms(document)), genomes, checksum)


def checked_campaign(path):
    """The document of a campaign, which has nothing in it that forbids it."""
    try:
        content = Path(path).read_bytes()
        document = json.loads(content)
    except ValueError as error:
        raise CampaignError([f"{path} is not valid JSON: {error}"]) from error
    if problems := campaign_problems(document):
        raise CampaignError(problems)
    return document, hashlib.sha256(content).hexdigest()


def campaign_arms(document):
    """The alignment arms of a campaign. Without a choice, only that of production runs."""
    return document.get("arms", [PRODUCTION_ARM])


def campaign_problems(document):
    """Every reason to refuse a campaign that the document itself shows."""
    if found := schema_problems(document, CAMPAIGN_SCHEMA):
        return found
    if not 0 < document["depth"] < math.inf:
        found.append(f"depth must be above 0, not {document['depth']}")
    arms = campaign_arms(document)
    if document["purpose"] == "test" and len(arms) > 1:
        found.append(f"A campaign with the purpose test has one arm, the one that was chosen before, not {' and '.join(arms)}. The scores of the test genome "
                     "in several arms would become a part of the choice")
    genomes = document["genomes"]
    found += [f"The genome {key} is there more than once" for key in repeated(genome["key"] for genome in genomes)]
    found += [f"The run {run_id} is there more than once" for run_id in repeated(run["run_id"] for genome in genomes for run in genome["runs"])]
    for genome in genomes:
        if problem := purpose_problem(genome["key"], document["purpose"]):
            found.append(problem)
        found += [f"{genome['key']}: the run key {key} is there more than once" for key in repeated(run["key"] for run in genome["runs"])]
        for run in genome["runs"]:
            name = f"{genome['key']}.{run['key']}"
            found += [*kind_problems(name, genome["key"], run), *public_problems(name, genome["key"], run)]
    return found


def kind_problems(name, genome, run):
    """A run is either a published alignment or a delivery, because their files are checked in different ways."""
    given = run.keys() & {"path", "checksum", "sample_id", "files"}
    if given not in ({"path", "checksum"}, {"sample_id", "files"}):
        yield f"{name}: give either path and checksum, for a published alignment, or sample_id and files, for what the sequencer wrote"
    for other in {found.upper() for found in GENOME_NAME.findall(run.get("sample_id", ""))} - {genome}:
        yield f"{name}: the sample_id {run['sample_id']} names {other}"


def public_problems(name, genome, run):
    """Compare a run with the list of public runs, if it is one of them."""
    public = PUBLIC_RUNS.get(run["run_id"])
    if public and public.genome != genome:
        yield f"{name}: the run {run['run_id']} is of {public.genome}"
    if public and "checksum" in run and public.checksum != run["checksum"]:
        yield f"{name}: the publisher states the checksum {public.checksum}, not {run['checksum']}"


def repeated(values):
    return [value for value, count in Counter(values).items() if count > 1]
