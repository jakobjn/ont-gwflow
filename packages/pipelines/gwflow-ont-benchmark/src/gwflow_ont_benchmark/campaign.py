"""The campaign manifest: which genomes are scored, for what, and at which depth."""

import json
import math
from collections import Counter
from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path

from gwflow_ont_samples import PUBLIC_RUNS, schema_problems
from gwflow_ont_scores import purpose_problem

from .arms import PRODUCTION_ARM
from .models import model_problems

CAMPAIGN_SCHEMA = json.loads(files(__package__).joinpath("campaign.schema.json").read_text())


class CampaignError(ValueError):
    """A campaign that must not run, with every reason."""

    def __init__(self, problems):
        super().__init__("\n".join(problems))


@dataclass(frozen=True)
class SourceRun:
    """The published alignment of one flow cell. The models are those in its read groups, and None before `validate`."""

    key: str
    run_id: str
    path: str
    checksum: str
    basecall_model: str | None = None
    modified_base_model: str | None = None

    @property
    def models(self):
        return self.basecall_model, self.modified_base_model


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


def load_campaign(path):
    """Load the manifest that `validate` wrote. gwflow does this on every command, so it opens no reads."""
    document = json.loads(Path(path).read_text())
    if problems := campaign_problems(document):
        raise CampaignError(problems)
    genomes = tuple(Genome(genome["key"], tuple(SourceRun(**run) for run in genome["runs"])) for genome in document["genomes"])
    if unread := [f"{genome.key}.{run.key}" for genome in genomes for run in genome.runs if None in run.models]:
        raise CampaignError([f"{', '.join(unread)}: not checked yet. Run `gwflow-ont-benchmark validate`"])
    if problems := [problem for genome in genomes for problem in model_problems(genome.key, {run.models for run in genome.runs})]:
        raise CampaignError(problems)
    return Campaign(document["purpose"], document["depth"], document["seed"], tuple(campaign_arms(document)), genomes)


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
            found += public_problems(f"{genome['key']}.{run['key']}", genome["key"], run)
    return found


def public_problems(name, genome, run):
    """Compare a run with the list of public runs, if it is one of them."""
    public = PUBLIC_RUNS.get(run["run_id"])
    if public and public.genome != genome:
        yield f"{name}: the run {run['run_id']} is of {public.genome}"
    if public and public.checksum != run["checksum"]:
        yield f"{name}: the publisher states the checksum {public.checksum}, not {run['checksum']}"


def repeated(values):
    return [value for value, count in Counter(values).items() if count > 1]
