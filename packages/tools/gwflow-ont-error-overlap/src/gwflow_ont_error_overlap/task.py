import json
import shlex
from collections.abc import Sequence
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import ErrorTable
from .parameters import SharingParameters
from .resources import Resources

PYTHON = ("micromamba", "run", "-p", "/opt/conda/envs/runtime", "python")
VERSIONS = shlex.join([*PYTHON, "-Ic", "import json, platform; print(json.dumps({'python': platform.python_version()}))"])
OUTPUTS = {"overlap": "overlap.json", "table": "overlap.tsv", "versions": "versions.json"}

LIMITATIONS = [
    "Hard regions cause errors in all callers, so independent callers also miss more variants together than chance gives for all regions. Compare them within a stratum.",
    "With few errors, the ratio is mostly chance. Read the counts beside it.",
    "Nothing outside the confident regions of the truth is judged, so errors that callers share there are not seen.",
    "All callsets come from the same reads and the same alignment. Errors of those are in every callset, and one genome cannot show how often they return in another one.",
]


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
def error_overlap(
    *,
    tables: Sequence[ErrorTable],
    parameters: SharingParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain how many missed variants and false calls each two callsets have in common, in each stratum."""
    if not all(isinstance(table, ErrorTable) for table in tables) or not isinstance(parameters, SharingParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected a list of ErrorTable, SharingParameters, and Resources")
    if len(tables) < 2 or len({table.callset for table in tables}) < len(tables):
        raise ValueError("tables must have at least two callsets, and each of them once")
    staged = {}
    for number, table in enumerate(tables):
        staged |= {f"{number}/events.tsv.gz": table.events, f"{number}/scores.json": table.scores}
    task = Task(inputs=[*staged.values()])
    target = task.target("overlap", inputs=task.inputs, stage_as=staged, outputs=[*OUTPUTS.values()],
                         cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    options = asdict(parameters) | {"callsets": [(table.callset, table.error_mode) for table in tables], "limitations": LIMITATIONS}
    program = files(__package__).joinpath("overlap.py").read_text()
    target << f"umask o=\n{shlex.join([*PYTHON, '-Ic', program, json.dumps(options)])}\n{VERSIONS} > versions.json"
    for name, path in OUTPUTS.items():
        task.retain(name, source=target.output(path), path=path)
    return task
