import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_error_overlap import ErrorTable, Resources, SharingParameters, error_overlap

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
for group, callers in {"small": ("deepvariant", "longcalld"), "svs": ("sniffles2", "svpg", "longcalld")}.items():
    gwf.task(
        error_overlap(
            tables=[ErrorTable(f"HG002.{caller}", profile["error_modes"][caller], f"{group}/{caller}.tsv.gz", f"{group}/{caller}.json") for caller in callers],
            parameters=SharingParameters(max_distance=profile["distance"][group]),
            resources=Resources(**profile["resources"]),
            image=os.environ.get("WORKFLOW_SIF"),
        ),
        alias="error_overlap",
        key=f"HG002.{group}",
        result_dir=f"HG002/{group}",
    )
