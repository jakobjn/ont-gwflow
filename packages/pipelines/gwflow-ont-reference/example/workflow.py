import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_reference import load_definition, register_reference

here = Path(__file__).resolve().parent
site = tomllib.loads((here / "site.toml").read_text())
gwf = Workflow(**site["workflow"])
definition = load_definition(here / "reference.json")
register_reference(gwf, definition, resources=site["resources"], images=site.get("images"))
