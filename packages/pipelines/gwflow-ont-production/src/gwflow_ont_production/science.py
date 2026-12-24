"""Load the science profile of this release."""

import tomllib
from importlib.resources import files


def science_parameters(stage):
    """The parameters of one stage by name, including the provisional ones."""
    parameters = tomllib.loads(files(__package__).joinpath("science-profile.toml").read_text())[stage]
    return parameters.pop("provisional", {}) | parameters
