"""The basecall models that the benchmark accepts. The list is its own, because the public reads have an older model than those of the laboratory."""

import json
from importlib.resources import files

from gwflow_ont_reference_bundle import BasecallModel

ACCEPTED_MODELS = {(model["basecall"], model["modified"]): BasecallModel(**model)
                   for model in json.loads(files(__package__).joinpath("basecall-models.json").read_text())}


def model_problems(name, models):
    """Why the reads of a run or a genome are refused. `models` holds a pair of a basecall and a modified-base model for each of its parts."""
    if len(models) > 1:
        return [f"{name}: the reads have different models, but a caller needs one: {'; '.join(sorted(map(describe, models)))}"]
    return [f"{name}: {describe(pair)} is not accepted. The benchmark accepts {'; '.join(map(describe, ACCEPTED_MODELS))}"
            for pair in models if pair not in ACCEPTED_MODELS]


def describe(pair):
    basecall, modified = pair
    return f"{basecall or 'an unknown model'} with {modified or 'no modified-base model'}"
