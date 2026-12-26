"""The entry file of the comparison of the alignment arms. Copy it to a new run directory with site.toml and criteria.json, after the campaigns have finished."""

import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_benchmark import register_comparison

here = Path(__file__).resolve().parent
site = tomllib.loads((here / "site.toml").read_text())
gwf = Workflow(**site["workflow"])
register_comparison(
    gwf,
    [here / campaign for campaign in site["campaigns"]],
    criteria=here / "criteria.json",
    resources=site["resources"],
    image=site.get("images", {}).get("arm_comparison"),
)
