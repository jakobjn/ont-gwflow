import json
import re
import shlex
from collections.abc import Mapping, Sequence
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import StatedValues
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

    A verdict can hold findings and what the referral states, so the first line keeps other users out of all new files.
    """
    text = files(__package__).joinpath(program).read_text()
    return f"umask o=\n{shlex.join([*PYTHON, '-Ic', text, *arguments])}\n{VERSIONS} > versions.json"


def _check_rules(rules, stated, not_assessed):
    if not rules or not all(re.fullmatch("[a-z][a-z0-9_]*", metric) for metric in rules):
        raise ValueError("Provide rules by the name of their metric, in lowercase letters, digits, and underscores")
    if not all(isinstance(rule, Rule) for rule in rules.values()):
        raise TypeError("Expected a Rule for each metric")
    for metric, rule in rules.items():
        if rule.stated and (stated is None or rule.stated not in stated.values):
            raise ValueError(f"The rule for {metric} needs the stated value {rule.stated}")
        needed = rule.stop_unless_passed
        if needed and (needed not in rules or rules[needed].stop_unless_passed):
            raise ValueError(f"The rule for {metric} depends on {needed}, which must have a rule of its own that depends on none")
    if unknown := not_assessed.keys() - rules.keys():
        raise ValueError(f"There is no rule for {', '.join(sorted(unknown))}")
    if not all(not_assessed.values()):
        raise ValueError("State the reason for every check that is not assessed")


@task_template
def quality_verdict(
    *,
    sample: str,
    gate: str,
    metrics: Sequence[object],
    rules: Mapping[str, Rule],
    stated: StatedValues | None = None,
    not_assessed: Mapping[str, str] | None = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the judgment of a sample's metrics. This Task succeeds whatever the outcome, and `quality_gate` acts on it.

    `metrics` are QC metrics documents. `not_assessed` gives the reasons for the checks that nothing measures in this run.
    """
    if not isinstance(resources, Resources) or not isinstance(stated, StatedValues | None):
        raise TypeError("Expected Resources and StatedValues")
    not_assessed = dict(not_assessed or {})
    _check_rules(rules, stated, not_assessed)
    if not metrics:
        raise ValueError("Provide at least one metrics document")
    task = Task(inputs=[*metrics])
    referral = [task.logical_input("stated", identity=dict(stated.values), files=stated.files, metadata={})] if stated else []
    target = task.target(
        "verdict",
        inputs=[*metrics, *referral],
        stage_as={f"metrics_{number}.json": document for number, document in enumerate(metrics)},
        outputs=["verdict.json", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    request = {"sample": sample, "gate": gate, "documents": len(metrics), "stated": bool(stated), "not_assessed": not_assessed,
               "rules": {metric: asdict(rule) for metric, rule in rules.items()}}
    target << _command("verdict.py", json.dumps(request))
    task.retain("verdict", source=target.output("verdict.json"), path="verdict.json")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task


@task_template
def quality_gate(*, verdict: object, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Fail with the message QUALITY STOP if a verdict says stop. Put it beside the verdict in a Composite Task.

    Whatever reads that composite then waits for the gate, and does not run after a stop.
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
    target << _command("gate.py")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task
