"""What gwflow plans for the arm, and for a caller of its alignment. `run_local.py` executes the example."""

import pytest

WORKFLOW = """
import json
from pathlib import Path

from gwflow import Task, Workflow, task_template
from gwflow_ont_align_vg import RESOURCES, IndexedGraph, SamplingParameters, align_vg
from gwflow_ont_samples import AlignedSample, SampleReads

settings = json.loads(Path("settings.json").read_text())


@task_template
def caller(sample):
    task = Task(inputs=[sample.bam, sample.bai])
    target = task.target("call", inputs=task.inputs, outputs=["calls.txt"], cores=1, memory="100m", walltime="00:01:00",
                         stage_as={"alignment.bam": sample.bam, "alignment.bam.bai": sample.bai}, image=image)
    target << "ls alignment.bam alignment.bam.bai > calls.txt"
    task.retain("calls", source=target.output("calls.txt"), path="calls.txt")
    return task


gwf = Workflow()
image = str(Path("placeholder.sif").resolve())
for sample in settings["samples"]:
    alignment = gwf.task(
        align_vg(reads=SampleReads(sample, {"R1": "reads.bam"}), graph=IndexedGraph("graph.gbz", "graph.hapl", "genome.fa.fai"),
                 parameters=SamplingParameters(16),
                 resources={child: RESOURCES.get(child, dict)(**options) for child, options in settings["resources"].items()},
                 images=dict.fromkeys(settings["images"], image)),
        alias="align", key=f"{sample}.A1")
    gwf.task(caller(AlignedSample(f"{sample}.A1", bam=alignment.outputs["bam"], bai=alignment.outputs["bai"])),
             alias="call", key=f"{sample}.A1")
"""
LIMITS = {"cores": 2, "memory": "2g", "walltime": "00:10:00"}
SETTINGS = {
    "samples": ["S1", "S2"],
    "resources": {"count": LIMITS | {"kmc_memory": 2}, "sample": LIMITS, "map": LIMITS},
    "images": ["count", "sample", "map"],
}


@pytest.fixture
def workflow(run_directory, tmp_path):
    entry = tmp_path / "workflow.py"
    entry.write_text(WORKFLOW)

    def create(**settings):
        run = run_directory(entry, files={"settings.json": SETTINGS | settings,
                                          **dict.fromkeys(("reads.bam", "graph.gbz", "graph.hapl", "genome.fa.fai"), "")})
        run.placeholder_image()
        return run
    return create


def test_each_sample_is_one_composite_whose_alignment_a_caller_takes(workflow):
    tasks = {name for sample in ("S1", "S2") for name in (
        f"call__{sample}.A1", *(f"align__{sample}.A1{child}" for child in ("", "/count", "/sample", "/map")))}
    assert workflow().plan() == dict.fromkeys(tasks, "run")


@pytest.mark.parametrize("settings, problem", [
    ({"resources": SETTINGS["resources"] | {"merge": {}}}, "exactly count, sample, map, not count, sample, map, merge"),
    ({"resources": {name: SETTINGS["resources"][name] for name in ("count", "map")}}, "exactly count, sample, map, not count, map"),
    ({"images": ["count", "sort"]}, "no child named sort, only count, sample, map"),
], ids=["unknown resources", "missing resources", "unknown image"])
def test_resources_and_images_must_name_the_children(workflow, settings, problem):
    result = workflow(**settings).gwflow("status", check=False)
    assert result.returncode and problem in result.stderr
