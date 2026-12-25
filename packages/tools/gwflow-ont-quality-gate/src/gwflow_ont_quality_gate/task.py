import json
import re
import shlex
from collections.abc import Mapping, Sequence
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import check_inputs
from .parameters import Rule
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


def _command(program, *arguments):
    """Run a program of this package, and then record the version of Python. The text of the program is part of the command.

    A verdict can hold findings, so the first line keeps other users out of all new files.
    """
    text = files(__package__).joinpath(program).read_text()
    return f"umask o=\n{shlex.join([*PYTHON, '-Ic', text, *arguments])}\n{VERSIONS} > versions.json"


def _check_rules(rules):
    if not rules or not all(re.fullmatch("[a-z][a-z0-9_]*", metric) for metric in rules):
        raise ValueError("Provide rules by the name of their metric, in lowercase letters, digits, and underscores")
    if not all(isinstance(rule, Rule) for rule in rules.values()):
        raise TypeError("Expected a Rule for each metric")


@task_template
def quality_verdict(
    *,
    sample: str,
    gate: str,
    metrics: Sequence[object],
    rules: Mapping[str, Rule],
    not_measured: Mapping[str, str] | None = None,
    limitations: Sequence[str] = (),
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the judgment of a sample's metrics. This Task succeeds whatever the outcome, and `quality_gate` acts on it.

    `metrics` are QC metrics documents. `not_measured` gives the reasons for the metrics that nothing measures in this run.
    `limitations` are sentences about what the gate never checks. The verdict repeats them, and they change no outcome.
    """
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    not_measured = dict(not_measured or {})
    _check_rules(rules)
    check_inputs(metrics, not_measured)
    if isinstance(limitations, str) or not all(limitations):
        raise ValueError("limitations must be a list of sentences")
    task = Task(inputs=[*metrics])
    target = task.target(
        "verdict",
        inputs=task.inputs,
        stage_as={f"metrics_{number}.json": document for number, document in enumerate(metrics)},
        outputs=["verdict.json", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    request = {"sample": sample, "gate": gate, "documents": len(metrics), "not_measured": not_measured,
               "rules": {metric: asdict(rule) for metric, rule in rules.items()}, "limitations": [*limitations]}
    target << _command("verdict.py", json.dumps(request))
    task.retain("verdict", source=target.output("verdict.json"), path="verdict.json")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task


@task_template
def quality_gate(*, verdict: object, private: bool = False, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Fail with the message QUALITY STOP if a verdict says stop. Put it beside the verdict in a Composite Task.

    Whatever reads that composite then waits for the gate, and does not run after a stop. Set `private` if a number or a flag is a
    finding: the job log then says only whether the sample may continue.
    """
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    task = Task(inputs=[verdict])
    target = task.target(
        "gate",
        inputs=[verdict],
        stage_as={"verdict.json": verdict},
        outputs=["passed.txt", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    target << _command("gate.py", "private" if private else "open")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task
