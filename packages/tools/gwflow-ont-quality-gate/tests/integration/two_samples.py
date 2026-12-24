"""A workflow entry file with a gate inside a Composite Task, for each sample of samples.json. `use` stands for a caller."""

import json
import os
from pathlib import Path

from gwflow import CompositeTask, Task, Workflow, shell, task_template
from gwflow_ont_quality_gate import Rule, StatedValues, quality_gate, quality_verdict

IMAGE = os.environ["WORKFLOW_SIF"]


@task_template
def gated(sample, metrics, sex):
    task = CompositeTask(inputs=[metrics])
    verdict = task.task(quality_verdict(
        sample=sample, gate="test", metrics=[metrics], image=IMAGE, stated=StatedValues({"sex": sex}, {"manifest": "samples.json"}),
        rules={"mean_depth": Rule(action="Sequence it again.", stop_below=30),
               "karyotype": Rule(action="Tell the laboratory.", expected=("46,XX", "46,XY"), otherwise="flag"),
               "sex": Rule(action="Compare it with the referral.", stated="sex", otherwise="flag")}), alias="verdict")
    task.task(quality_gate(verdict=verdict.outputs["verdict"], image=IMAGE), alias="gate")
    task.retain("verdict", source=verdict.outputs["verdict"])
    return task


@task_template
def use(verdict):
    task = Task(inputs=[verdict])
    target = task.target("use", inputs=[verdict], outputs=["used.json"])
    target << shell("wc -c < {verdict} > used.json", verdict=verdict)
    task.retain("used", source=target.output("used.json"), path="used.json")
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "200m", "walltime": "00:05:00"})
for sample, sex in json.loads(Path(__file__).with_name("samples.json").read_text()).items():
    gate = gwf.task(gated(sample, f"{sample}.json", sex), alias="gated", key=sample, result_dir=f"{sample}/gated")
    gwf.task(use(gate.outputs["verdict"]), alias="use", key=sample, result_dir=f"{sample}/use")
