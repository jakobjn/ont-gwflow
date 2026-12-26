import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM

from .inputs import UnassessedModule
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


@task_template
def unassessed_modules(
    *,
    sample: str,
    modules: Mapping[str, UnassessedModule],
    after: object = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a module result for each module that does not run, under the name of the module. It says that none of its loci was assessed, and why.

    `after` is a result of the sample that must exist first. The Task does not read it.
    """
    if not all(isinstance(module, UnassessedModule) for module in modules.values()) or not isinstance(resources, Resources):
        raise TypeError("Expected UnassessedModule and Resources")
    if not sample or not modules:
        raise ValueError("Provide the sample, and at least one module")
    results = {name: f"{name}.json" for name in modules} | {"versions": "versions.json"}
    task = Task(inputs=[after] if after else [])
    target = task.target("write", inputs=task.inputs, outputs=[*results.values()], cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    request = {"sample": sample, "modules": {name: {"loci": [locus.record() for locus in module.loci], "cause": module.cause, "reason": module.reason}
                                             for name, module in modules.items()}}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("write.py").read_text()
    command = ["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps(request)]
    target << f"umask o=\n{shlex.join(command)}"
    for name, path in results.items():
        task.retain(name, source=target.output(path), path=path)
    return task
