"""Load the science profile of this release."""

import tomllib
from importlib.resources import files


def science_parameters(stage):
    """The parameters of one stage by name, including the provisional ones."""
    parameters = _stage(stage)
    return parameters.pop("provisional", {}) | parameters


def provisional_parameters(stage):
    """The names of the parameters of a stage that have not been validated."""
    return tuple(_stage(stage).get("provisional", {}))


def _stage(stage):
    return tomllib.loads(files(__package__).joinpath("science-profile.toml").read_text())[stage]
