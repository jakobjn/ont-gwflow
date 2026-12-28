"""Load the science profile of this release."""

import hashlib
import tomllib
from importlib.resources import files


def science_parameters(stage):
    """The parameters of one stage by name, including the provisional ones."""
    parameters = _stage(stage)
    return parameters.pop("provisional", {}) | parameters


def provisional_parameters(stage):
    """The names of the parameters of a stage that have not been validated."""
    return tuple(_stage(stage).get("provisional", {}))


def provisional_values():
    """The values that have not been validated, by stage and name. A stage that is a Composite Task has a table for each child."""
    return {stage: table["provisional"] for stage, table in _profile().items() if isinstance(table, dict) and "provisional" in table}


def profile_version():
    return _profile()["version"]


def profile_sha256():
    """The checksum of the file with all values, as in the manifest of a release."""
    return hashlib.sha256(_text()).hexdigest()


def _stage(stage):
    return _profile()[stage]


def _profile():
    return tomllib.loads(_text().decode())


def _text():
    return files(__package__).joinpath("science-profile.toml").read_bytes()
