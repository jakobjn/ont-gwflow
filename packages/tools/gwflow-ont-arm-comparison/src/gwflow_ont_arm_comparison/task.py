import json
import shlex
from collections.abc import Sequence
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import ArmScores, CpuHours
from .parameters import BootstrapParameters, Criteria
from .resources import Resources

PYTHON = ("micromamba", "run", "-p", "/opt/conda/envs/runtime", "python")
VERSIONS = shlex.join([*PYTHON, "-Ic", "import json, platform, numpy, scipy; print(json.dumps({'python': platform.python_version(), "
                                       "'numpy': numpy.__version__, 'scipy': scipy.__version__}))"])
OUTPUTS = {"comparison": "comparison.json", "report": "comparison.html", "versions": "versions.json"}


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
def arm_comparison(
    *,
    scores: Sequence[ArmScores],
    fai: str | Path,
    production_arm: str,
    criteria: Criteria,
    parameters: BootstrapParameters,
    cpu_hours: CpuHours | None = None,
    limitations: Sequence[str] = (),
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the differences between the arms, and what the adoption rule says about each. It changes nothing in production. A person decides that.

    `limitations` says what differs between these arms beside the alignment. The page shows it.
    """
    if not scores or not all(isinstance(item, ArmScores) for item in scores):
        raise TypeError("Expected a list of ArmScores")
    if not isinstance(criteria, Criteria) or not isinstance(parameters, BootstrapParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected Criteria, BootstrapParameters, and Resources")
    if cpu_hours is not None and not isinstance(cpu_hours, CpuHours):
        raise TypeError("Expected CpuHours")
    if not fai:
        raise ValueError("The comparison needs the index of the reference")
    wanted = {(score["stage"], score["scorer"]) for score in criteria.document["scores"]}
    scores = sorted((item for item in scores if (item.stage, item.scorer) in wanted), key=lambda item: item.name)
    names = {(item.genome, item.arm, item.stage, item.scorer) for item in scores}
    if len(names) < len(scores):
        raise ValueError("scores must have each genome, arm, stage, and scorer once")
    check_arms(names, wanted, production_arm)
    staged = {"genome.fa.fai": fai}
    for number, item in enumerate(scores):
        staged |= {f"{number}/scores.json": item.scores, f"{number}/places": item.places}
    task = Task(inputs=[*staged.values()])
    target = task.target("comparison", inputs=task.inputs, stage_as=staged, outputs=[*OUTPUTS.values()],
                         cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    request = {"production_arm": production_arm, "criteria": dict(criteria.document), "bootstrap": asdict(parameters), "limitations": list(limitations),
               "scores": [{name: getattr(item, name) for name in ("genome", "arm", "stage", "scorer")} for item in scores],
               "cpu_hours": cpu_hours and {"rows": [dict(row) for row in cpu_hours.rows], "limitations": list(cpu_hours.limitations)}}
    program = files(__package__).joinpath("compare.py").read_text()
    target << f"umask o=\n{shlex.join([*PYTHON, '-Ic', program, json.dumps(request)])}\n{VERSIONS} > versions.json"
    for name, path in OUTPUTS.items():
        task.retain(name, source=target.output(path), path=path)
    return task


def check_arms(names, wanted, production_arm):
    """Every arm is compared with that of production on the same genomes and the same scores. Something that is missing must not look like a smaller comparison."""
    arms = {arm for _, arm, _, _ in names}
    if production_arm not in arms or len(arms) < 2:
        raise ValueError(f"The comparison needs {production_arm}, the arm of production, and another arm, not only {', '.join(sorted(arms)) or 'nothing'}")
    problems = []
    for genome, arm in sorted({(genome, arm) for genome, arm, _, _ in names}):
        mine, others = ({name[2:] for name in names if name[0] == genome and (name[1] == arm) is same} for same in (True, False))
        problems += [f"{genome} has no {stage}/{scorer} in {arm}, but another arm has it" for stage, scorer in sorted(others - mine)]
        if (genome, production_arm) not in {name[:2] for name in names}:
            problems.append(f"{genome} has {arm}, but not {production_arm}")
    problems += [f"No genome has {stage}/{scorer}, which the criteria name" for stage, scorer in sorted(wanted - {name[2:] for name in names})]
    for arm in sorted(arms):
        lacking = wanted.intersection(name[2:] for name in names) - {name[2:] for name in names if name[1] == arm}
        problems += [f"{arm} has {stage}/{scorer} in no genome, so the rule cannot be applied to it" for stage, scorer in sorted(lacking)]
    if problems:
        raise ValueError("\n  ".join(["The scores do not fit together:", *problems]))
