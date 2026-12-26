"""Compare the scores of three alignment arms. All files here are invented, also the numbers and the margins."""

import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_arm_comparison import ArmScores, BootstrapParameters, CpuHours, Criteria, Resources, arm_comparison

here = Path(__file__).resolve().parent
gwf = Workflow()
gwf.task(
    arm_comparison(
        # The directories are genome, arm, stage, and scorer.
        scores=[ArmScores(*path.parts[-5:-1], scores=path, places=path.with_name("places.gz")) for path in sorted(here.glob("scores/*/*/*/*/scores.json"))],
        fai=here / "genome.fa.fai",
        production_arm="A3",
        criteria=Criteria.load(here / "criteria.json"),
        cpu_hours=CpuHours.load([here / "cpu-hours.json"]),
        parameters=BootstrapParameters(),
        limitations=["All numbers are invented."],
        resources=Resources(memory="1g", walltime="00:30:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="arm_comparison",
    key="arms",
    result_dir="comparison",
)
