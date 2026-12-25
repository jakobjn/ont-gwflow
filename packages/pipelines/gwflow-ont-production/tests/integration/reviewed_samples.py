"""A workflow entry file with the review part of the pipeline. Small Tasks that copy files take the place of the alignment and the callers."""

import json
import os
import tomllib
from pathlib import Path

from gwflow import CompositeTask, Task, Workflow, shell, task_template
from gwflow_ont_production import load_run
from gwflow_ont_production.review import CALLSETS, NOT_SHOWN, Reviews
from gwflow_ont_reference_fetch import load_bundle

here = Path(__file__).resolve().parent
site = tomllib.loads((here / "site.toml").read_text())
image = os.environ["WORKFLOW_SIF"]


@task_template
def copy(files, after=None):
    task = Task(inputs=[*files.values(), *filter(None, [after])])
    target = task.target("copy", inputs=task.inputs, outputs=[*files])
    target << shell(" && ".join(f"cp {{{name}}} {name}" for name in files), **files)
    for name in files:
        task.retain(name, source=target.output(name), path="verdict.json" if name == "verdict" else name)
    return task


@task_template
def gate(verdict):
    task = Task(inputs=[verdict])
    task.target("gate", inputs=task.inputs, outputs=["passed"]) << shell("! grep '\"outcome\": \"stop\"' {verdict} && touch passed", verdict=verdict)
    return task


@task_template
def align(verdict):
    task = CompositeTask(inputs=[verdict])
    judged = task.task(copy({"verdict": verdict}), alias="verdict")
    task.task(gate(judged.outputs["verdict"]), alias="gate")
    task.retain("verdict", source=judged.outputs["verdict"])
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "100m", "walltime": "00:05:00"})
manifest = load_run(here / "run.json")
reviews = Reviews.prepare(here / "reviews", manifest, bundle=load_bundle(os.environ["BUNDLE"], checksums=False),
                          release_manifest=here / site["release"]["manifest"] if "release" in site else None,
                          resources=dict.fromkeys(["review", "report"], {"memory": "300m"}), images=dict.fromkeys(["review", "report"], image))
for sample in manifest.open_samples:
    key, folder = f"{sample.key}.A3", f"{sample.key}/A3"
    tasks = {"align": gwf.task(align(f"{sample.key}.json"), alias="align", key=key, result_dir=folder)}
    results = [name.split("/") for name in CALLSETS | NOT_SHOWN]
    for stage in sorted({stage for stage, _ in results}):
        outputs = {name: f"{sample.key}.vcf.gz" for owner, name in results if owner == stage}
        tasks[stage] = gwf.task(copy(outputs, after=tasks["align"].outputs["verdict"]), alias=stage, key=key, result_dir=f"{folder}/{stage}")
    reviews.register(gwf, sample, "A3", tasks)
