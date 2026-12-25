import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_quality_gate import Resources, Rule, quality_gate, quality_verdict

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
resources = Resources(**profile["resources"])
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
verdict = gwf.task(
    quality_verdict(
        sample="S1",
        gate="alignment",
        metrics=["depth.json", "karyotype.json"],
        rules={
            "mean_depth": Rule(action="Sequence the sample again.", provisional=True, **profile["mean_depth"]),
            "contamination": Rule(action="Repeat the extraction.", **profile["contamination"]),
            "karyotype": Rule(action="Confirm it with another method.", expected=("46,XX", "46,XY"), otherwise="flag"),
        },
        not_assessed={"contamination": "This example has no contamination panel."},
        limitations=["This gate does not verify the identity of the sample."],
        resources=resources,
        image=image,
    ),
    alias="verdict",
    key="S1",
    result_dir="S1/verdict",
)
gwf.task(
    quality_gate(verdict=verdict.outputs["verdict"], resources=resources, image=image),
    alias="gate",
    key="S1",
    result_dir="S1/gate",
)
