"""A workflow entry file with the review part of the pipeline. Small Tasks that copy files take the place of everything before it."""

import json
import os
import tomllib
from pathlib import Path

from gwflow import CompositeTask, Task, Workflow, shell, task_template
from gwflow_ont_clinical_report import Alignment
from gwflow_ont_production import load_run
from gwflow_ont_production.review import Reviews
from gwflow_ont_reference_fetch import load_bundle

here = Path(__file__).resolve().parent
GATES = "align/verdict", "calls/verdict"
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
def judged(verdict, files, after=None):
    """A Composite Task with a gate, like those of the alignment and of the callers."""
    task = CompositeTask(inputs=[verdict, *{*files.values()}, *filter(None, [after])])
    written = task.task(copy({"verdict": verdict}, after=after), alias="verdict")
    task.task(gate(written.outputs["verdict"]), alias="gate")
    task.retain("verdict", source=written.outputs["verdict"])
    if files:
        copied = task.task(copy(files, after=after), alias="callers")
        for name in files:
            task.retain(name, source=copied.outputs[name])
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "100m", "walltime": "00:05:00"})
manifest = load_run(here / "run.json")
reviews = Reviews.prepare(here / "reviews", here / "referrals", manifest, bundle=load_bundle(here / "bundle.json", checksums=False),
                          release_manifest=here / site["release"]["manifest"] if "release" in site else None,
                          resources=dict.fromkeys(["review", "report"], {"memory": "300m"}), images=dict.fromkeys(["review", "report"], image))
probands = {family.proband: family for family in manifest.families}
results = {}
for sample in manifest.open_samples:
    key, folder = f"{sample.key}.A3", f"{sample.key}/A3"
    # The names of all results, and the file of each one
    files = json.loads((here / f"{sample.key}.json").read_text())
    names = {name.replace("/", "_"): name for name in files if name not in GATES and (sample.key in probands or not name.startswith("family/"))}
    aligned = gwf.task(judged(files["align/verdict"], {}), alias="align", key=key, result_dir=folder).outputs["verdict"]
    called = gwf.task(judged(files["calls/verdict"], {name: files[names[name]] for name in names}, after=aligned), alias="calls", key=key, result_dir=f"{folder}/calls").outputs
    results[sample.key] = {"align/verdict": aligned, "calls/verdict": called["verdict"]} | {name: called[output] for output, name in names.items()}
for sample in manifest.open_samples:
    family = probands.get(sample.key)
    parents = {role: results[getattr(family, role)] for role in ("mother", "father") if family and getattr(family, role) in results}
    reviews.register(gwf, sample, "A3", results[sample.key], {role: Alignment(found["haplotag/bam"], found["haplotag/bai"]) for role, found in parents.items()})
