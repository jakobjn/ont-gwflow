import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_mosdepth import DepthParameters, Resources, mosdepth_windows
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    mosdepth_windows(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        windows="windows.bed",
        parameters=DepthParameters(**profile["depth"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="depth",
    key="S1.A3",
    result_dir="S1/A3/depth",
)
