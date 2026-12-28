import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_family_result import INFO, JOINT_COLUMNS, NEW_COLUMNS, STATES
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import Callset

from .inputs import Person, Reference
from .parameters import CheckParameters, ComparisonParameters
from .resources import CheckResources, Resources

PARENTS = "mother", "father"
OUTPUTS = {"origins": "origins.vcf.gz", "origins_tbi": "origins.vcf.gz.tbi", "new_variants": "new_variants.tsv", "joint_calls": "joint_calls.tsv"}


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


def _command(parts, options):
    """Run a program of this package in the environment of the image. Its text is in the command, because gwflow tracks only that.

    A message can say something about the family, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    name = parts[-1]
    program = "".join(files(__package__).joinpath(f"{part}.py").read_text() for part in ("common", *parts))
    script = f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(options))} > {name}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {name}.log >&2
    else
        echo "A file could not be read. The messages are in {name}.log in the work directory of this job." >&2
    fi
    exit 1
}}"""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


def _sample(person):
    return person.key.partition(".")[0]


@task_template
def family_check(
    *,
    family: str,
    child: IntegratedCallset,
    mother: IntegratedCallset | None = None,
    father: IntegratedCallset | None = None,
    parameters: CheckParameters,
    resources: CheckResources = CheckResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain check.json: whether the samples of a family fit together. Only the laboratory may see it."""
    people = {"child": child} | {role: person for role, person in zip(PARENTS, (mother, father)) if person is not None}
    if not all(isinstance(person, IntegratedCallset) for person in people.values()):
        raise TypeError("Expected IntegratedCallset for each person")
    if not isinstance(parameters, CheckParameters) or not isinstance(resources, CheckResources):
        raise TypeError("Expected CheckParameters and CheckResources")
    if len(people) < 2:
        raise ValueError("family_check needs at least one parent")
    if len({_sample(person) for person in people.values()}) < len(people):
        raise ValueError("The people of a family must be different samples")
    staged = {}
    for role, person in people.items():
        staged |= {f"{role}/calls.vcf.gz": person.vcf, f"{role}/callable.bed.gz": person.callable, f"{role}/findings.json": person.findings}
    task = Task(inputs=[*staged.values()])
    target = task.target("relate", inputs=task.inputs, stage_as=staged, outputs=["check.json", "versions.json"], cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    target << _command(["relate"], {"family": family, "samples": {role: _sample(person) for role, person in people.items()}, **asdict(parameters)})
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    task.retain("check", source=target.output("check.json"), path="check.json")
    return task


@task_template
def inheritance(
    *,
    family: str,
    child: Person,
    mother: Person | None = None,
    father: Person | None = None,
    parents: object,
    check: object | None = None,
    joint: Callset | None = None,
    reference: Reference,
    parameters: ComparisonParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the files of a FamilyResult. `mother` and `father` are the parents who can be compared, and without any, the Task retains family.json with the reason and versions.json.

    `parents` is a file with the consent of each compared parent, and why another one is not compared. The README shows it. It is a file because other users can read the command of a job.
    `check` is check.json of `family_check`, and `joint` the joint structural variants of the sample and all compared parents, in this order.
    """
    compared = {role: parent for role, parent in zip(PARENTS, (mother, father)) if parent is not None}
    if not all(isinstance(person, Person) for person in (child, *compared.values())):
        raise TypeError("Expected Person for the child and each compared parent")
    if joint is not None and not isinstance(joint, Callset) or not isinstance(reference, Reference):
        raise TypeError("Expected Callset and Reference")
    if not isinstance(parameters, ComparisonParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected ComparisonParameters and Resources")
    if not parents:
        raise ValueError("inheritance needs the file about the parents")
    if bool(compared) != bool(check):
        raise ValueError("inheritance needs check exactly if a parent is compared")
    if len({_sample(person.calls) for person in (child, *compared.values())}) < 1 + len(compared):
        raise ValueError("The people of a family must be different samples")

    staged = {"child/findings.json": child.calls.findings, "parents.json": parents}
    if compared:
        staged |= {"check.json": check, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai, "repeats.bed": reference.tandem_repeats}
        staged |= {"par.bed": reference.par_regions} if reference.par_regions else {}
        staged |= {"joint.vcf.gz": joint.vcf, "joint.vcf.gz.tbi": joint.tbi} if joint else {}
        for role, person in {"child": child, **compared}.items():
            calls, alignment = person.calls, person.alignment
            staged |= {f"{role}/{name}": file for name, file in {
                "findings.json": calls.findings, "calls.vcf.gz": calls.vcf, "calls.vcf.gz.tbi": calls.tbi, "callable.bed.gz": calls.callable, "callable.bed.gz.tbi": calls.callable_tbi,
                "unanswered.bed.gz": calls.unanswered, "unanswered.bed.gz.tbi": calls.unanswered_tbi, "alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai}.items()}
    outputs = {"family": "family.json", "versions": "versions.json"} | (OUTPUTS if compared else {})
    cores = resources.cores if compared else 1
    options = {
        "family": family, "sample": _sample(child.calls), "compared": [*compared], "joint": joint is not None, "cores": cores, **asdict(parameters), "modules": [*parameters.modules],
        "states": STATES, "info": INFO, "new_columns": NEW_COLUMNS, "joint_columns": JOINT_COLUMNS}
    task = Task(inputs=[*staged.values()])
    target = task.target("compare", inputs=task.inputs, stage_as=staged, outputs=[*outputs.values()], cores=cores, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    target << _command(["records", "reads", "compare", "inherit"], options)
    for name, path in outputs.items():
        task.retain(name, source=target.output(path), path=path)
    return task
