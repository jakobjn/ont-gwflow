import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import RunMetrics
from .resources import Resources


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def read_qc(
    *,
    metrics: RunMetrics,
    alignment: AlignedSample,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the length, quality, and yield of a sample's reads, and how many of them its alignment holds."""
    if not isinstance(metrics, RunMetrics) or not isinstance(alignment, AlignedSample) or not isinstance(resources, Resources):
        raise TypeError("Expected RunMetrics, AlignedSample, and Resources")
    documents = [*metrics.runs.values()]
    task = Task(inputs=[*documents, alignment.bam])
    target = task.target(
        "read_qc",
        inputs=task.inputs,
        stage_as={"alignment.bam": alignment.bam} | {f"run_{number}.json": document for number, document in enumerate(documents)},
        outputs=["metrics.json", "versions.json"],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("combine.py").read_text()
    # Other users must not read the work files.
    target << _command(f"""umask o=
samtools flagstat -@ {resources.cores - 1} -O json alignment.bam > flagstat.json
python -Ic {shlex.quote(program)} {len(documents)}
samtools=$(samtools --version-only)
python=$(python -Ic 'import platform; print(platform.python_version())')
printf '{{"python": "%s", "samtools": "%s"}}\\n' "${{python:?}}" "${{samtools%%+*}}" > versions.json""")
    for name in ("metrics", "versions"):
        task.retain(name, source=target.output(f"{name}.json"), path=f"{name}.json")
    return task
