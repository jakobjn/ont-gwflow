"""A workflow in which one Task makes the reads of a run, and the intake Task takes them."""

import os
from pathlib import Path

from gwflow import Task, Workflow, shell, task_template
from gwflow_ont_read_intake import FilterParameters, PreparedRun, Resources, read_intake

here = Path(__file__).resolve().parent


@task_template
def prepare(*, source):
    task = Task(inputs=[source])
    target = task.target("copy", inputs=[source], outputs=["copy.bam"], cores=1, memory="100m", walltime="00:01:00")
    target << shell("cp {source} copy.bam", source=source)
    task.retain("reads", source=target.output("copy.bam"), path="copy.bam")
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
prepared = gwf.task(prepare(source=here / "reads.bam"), alias="prepare", key="R1")
run = PreparedRun(run_id="run-1", basecall_model="a", modified_base_model="b", reads=prepared.outputs["reads"])
gwf.task(read_intake(run=run, parameters=FilterParameters(9.0), resources=Resources(cores=1, memory="1g"), image=os.environ["WORKFLOW_SIF"]),
         alias="intake", key="R1", result_dir="intake")
