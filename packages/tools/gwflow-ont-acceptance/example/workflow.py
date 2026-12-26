"""Judge the evidence for the acceptance of a release. All files here are invented, also the numbers and the targets."""

import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_acceptance import Criteria, Evidence, Release, acceptance_evaluation

here = Path(__file__).resolve().parent
gwf = Workflow()
gwf.task(
    acceptance_evaluation(
        release=Release.load(here / "release.json"),
        criteria=Criteria.load(here / "criteria.json"),
        evidence=Evidence.load(here / "evidence.json"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="acceptance",
    key="release",
    result_dir="acceptance",
)
