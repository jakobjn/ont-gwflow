import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import NotMeasured, WindowDepths
from .parameters import KaryotypeParameters
from .resources import Resources

PYTHON = ("micromamba", "run", "-p", "/opt/conda/envs/runtime", "python")
VERSIONS = shlex.join([*PYTHON, "-Ic", "import json, platform; print(json.dumps({'python': platform.python_version()}))"])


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
def karyotype(
    *,
    depths: WindowDepths | NotMeasured,
    parameters: KaryotypeParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the number of copies of each chromosome, and the karyotype if the depth is clear enough."""
    if not isinstance(depths, WindowDepths | NotMeasured) or not isinstance(parameters, KaryotypeParameters):
        raise TypeError("Expected WindowDepths or NotMeasured, and KaryotypeParameters")
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    measured = isinstance(depths, WindowDepths)
    task = Task(inputs=[depths.bed] if measured else [])
    target = task.target(
        "karyotype",
        inputs=task.inputs,
        stage_as={"windows.bed.gz": depths.bed} if measured else {},
        outputs=["karyotype.json", "metrics.json", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    options = asdict(parameters) | {"not_measured": None if measured else depths.reason}
    program = files(__package__).joinpath("estimate.py").read_text()
    # A karyotype is a finding, so other users get no access to the files.
    target << f"umask o=\n{shlex.join([*PYTHON, '-Ic', program, json.dumps(options)])}\n{VERSIONS} > versions.json"
    for name in ("karyotype", "metrics", "versions"):
        task.retain(name, source=target.output(f"{name}.json"), path=f"{name}.json")
    return task
