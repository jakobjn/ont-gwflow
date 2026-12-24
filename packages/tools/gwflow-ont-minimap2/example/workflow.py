import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_minimap2 import IndexParameters, ReferenceFasta, Resources, minimap2_index

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    minimap2_index(
        reference=ReferenceFasta("genome.fa"),
        parameters=IndexParameters(**profile["index"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="index",
    key="example",
    result_dir="index",
)
