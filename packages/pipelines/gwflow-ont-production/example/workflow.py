"""The entry file of a production run directory. Copy it there with site.toml, beside the run.json that `validate` wrote."""

import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_production import load_run, register_production
from gwflow_ont_reference_fetch import load_bundle

here = Path(__file__).resolve().parent
site = tomllib.loads((here / "site.toml").read_text())
gwf = Workflow(**site["workflow"])
register_production(
    gwf,
    load_run(here / "run.json"),
    manifest_file=here / "run.json",
    bundle=load_bundle(here / site["reference"]["bundle"], checksums=False),
    resources=site["resources"],
    images=site.get("images"),
    reviews=here / "reviews",
    release_manifest=here / site["release"]["manifest"] if "release" in site else None,
)
