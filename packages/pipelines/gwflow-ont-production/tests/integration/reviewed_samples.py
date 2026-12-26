"""A workflow entry file with the review part of the pipeline. Small Tasks that copy files take the place of the alignment and the callers."""

import json
import os
import tomllib
from pathlib import Path

from gwflow import CompositeTask, Task, Workflow, shell, task_template
from gwflow_ont_production import load_run
from gwflow_ont_production.review import CALLSETS, NOT_SHOWN, Reviews
from gwflow_ont_reference_fetch import load_bundle
from gwflow_ont_targeted_modules import MODULES

here = Path(__file__).resolve().parent
# The results that the pipeline has besides those of the merged callset. Five modules do not run here, but they have a result too.
SKIPPED = {"locityper": "The reference bundle has no locityper_loci.", "parakit": "The reference bundle has no parakit_graph.",
           "mitoscope": "The reference bundle has no mitoscope_fasta.", "repeats": "The laboratory has not chosen which repeats to look at.",
           "modkit": "The science profile of this pipeline switches this module off. The license of modkit allows its use for research only."}
MODULE_RESULTS = [f"modules/{name}_result" for name in (*MODULES, "never_assessed")]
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
reviews = Reviews.prepare(here / "reviews", manifest, bundle=load_bundle(os.environ["BUNDLE"], checksums=False),
                          release_manifest=here / site["release"]["manifest"] if "release" in site else None,
                          resources=dict.fromkeys(["review", "report"], {"memory": "300m"}), images=dict.fromkeys(["review", "report"], image),
                          skipped_modules=SKIPPED)
for sample in manifest.open_samples:
    key, folder = f"{sample.key}.A3", f"{sample.key}/A3"
    aligned = gwf.task(judged(f"{sample.key}.json", {}), alias="align", key=key, result_dir=folder).outputs["verdict"]
    of_family = ["family/family", "family/new_variants", "family/versions"] if any(family.proband == sample.key for family in manifest.families) else []
    names = {name.replace("/", "_"): name for name in [*CALLSETS, *NOT_SHOWN, *MODULE_RESULTS, *of_family]}
    called = gwf.task(judged(f"{sample.key}.calls.json", dict.fromkeys(names, f"{sample.key}.vcf.gz"), after=aligned),
                      alias="calls", key=key, result_dir=f"{folder}/calls").outputs
    reviews.register(gwf, sample, "A3", {"align/verdict": aligned, "calls/verdict": called["verdict"]} | {
        name: called[output] for output, name in names.items()})
