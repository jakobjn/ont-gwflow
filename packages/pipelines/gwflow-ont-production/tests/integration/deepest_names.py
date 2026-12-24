"""A workflow entry file with the longest names that the pipeline may use: three levels, each with 24 characters."""

from pathlib import Path

from gwflow import CompositeTask, Task, Workflow, task_template
from gwflow_ont_production import load_run

ALIAS = "a" * 24


@task_template
def tool():
    task = Task(inputs=[])
    task.target("t" * len("gwflow_complete"), inputs=[], outputs=["out.txt"]) << "touch out.txt"
    return task


@task_template
def inner():
    task = CompositeTask(inputs=[])
    task.task(tool(), alias=ALIAS, key="chr22")
    return task


@task_template
def outer():
    task = CompositeTask(inputs=[])
    task.task(inner(), alias=ALIAS)
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "100m", "walltime": "00:05:00"})
for sample in load_run(Path(__file__).with_name("run.json")).open_samples:
    for run in sample.runs:
        gwf.task(outer(), alias=ALIAS, key=sample.run_key(run))
