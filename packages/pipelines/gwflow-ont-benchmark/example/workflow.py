"""The entry file of a benchmark campaign. Copy it to a new run directory with site.toml, beside the campaign.json that `validate` wrote."""

import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_benchmark import load_campaign, register_benchmark
from gwflow_ont_reference_fetch import load_bundle

here = Path(__file__).resolve().parent
site = tomllib.loads((here / "site.toml").read_text())
gwf = Workflow(**site["workflow"])
register_benchmark(
    gwf,
    load_campaign(here / "campaign.json"),
    bundle=load_bundle(here / site["reference"]["bundle"], checksums=False),
    resources=site["resources"],
    images=site.get("images"),
)
