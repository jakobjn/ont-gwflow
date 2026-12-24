import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_quality_gate import Resources, Rule, StatedValues, quality_gate, quality_verdict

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
            "sex": Rule(action="Compare the sample with its referral.", stated="sex", otherwise="flag"),
        },
        stated=StatedValues({"sex": "female"}, {"manifest": "run.json"}),
        not_assessed={"contamination": "This example has no contamination panel."},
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
