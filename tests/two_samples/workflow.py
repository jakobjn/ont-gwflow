"""Measure and report each sample in run.json, as a small stand-in for a pipeline."""

import json
from pathlib import Path

from gwflow import Task, Workflow, shell, task_template


@task_template
def measure(reads, seconds):
    task = Task(inputs=[reads])
    target = task.target("measure", inputs=[reads], outputs=["depth.txt"])
    target << shell(f"sleep {seconds}; " "grep -E '^[0-9]+$' {reads} > depth.txt || (echo no depth in {reads} >&2; exit 1)",
                    reads=reads)
    task.retain("depth", source=target.output("depth.txt"), path="depth.txt")
    return task


@task_template
def report(depth):
    task = Task(inputs=[depth])
    target = task.target("write", inputs=[depth], outputs=["report.txt"])
    target << shell("sed 's/^/depth /' {depth} > report.txt", depth=depth)
    task.retain("report", source=target.output("report.txt"), path="report.txt")
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "100m", "walltime": "00:05:00"})
for sample in json.loads(Path("run.json").read_text())["samples"]:
    key = sample["key"]
    measured = gwf.task(measure(sample["reads"], sample.get("seconds", 0)), key=key, result_dir=f"{key}/measure")
    gwf.task(report(measured.outputs["depth"]), key=key, result_dir=f"{key}/report")
