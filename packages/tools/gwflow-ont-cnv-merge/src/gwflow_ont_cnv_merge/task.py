import json
import shlex
from collections.abc import Mapping
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .parameters import MergeParameters
from .resources import Resources

CALLERS = "spectre", "qdnaseq", "cnvpytor"
RETAINED = {"cnvs": "cnvs.json", "vcf": "cnvs.vcf.gz", "tbi": "cnvs.vcf.gz.tbi", "versions": "versions.json"}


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


@task_template
def merge_cnvs(
    *,
    calls: Mapping[str, object],
    not_assessed: Mapping[str, str],
    fai: object,
    parameters: MergeParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain one callset from the depth calls documents of the callers.

    `calls` holds the document of each caller that runs, and `not_assessed` the reason for each that does not. Together they name every caller.
    """
    if not isinstance(parameters, MergeParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected MergeParameters and Resources")
    if sorted([*calls, *not_assessed]) != sorted(CALLERS):
        raise ValueError(f"Provide either the calls or a reason for each of {', '.join(CALLERS)}")
    if not all(calls.values()) or not all(not_assessed.values()) or not fai:
        raise ValueError("Provide a file for each caller that runs, a reason for each other one, and the index of the reference")
    staged = {f"{caller}.json": document for caller, document in calls.items()} | {"genome.fa.fai": fai}
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "merge",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    request = asdict(parameters) | {"callers": sorted(calls), "not_assessed": dict(sorted(not_assessed.items()))}
    program = files(__package__).joinpath("merge.py").read_text()
    command = ["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps(request)]
    # A variant is a finding, so other users get no access to the files. The job log is open to them, so the messages go to a file.
    target << f"""umask o=
if ! {shlex.join(command)} > merge.log 2>&1; then
    echo "The merge failed. Its messages can hold findings, so they are in merge.log in the work directory of this job." >&2
    exit 1
fi"""
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
