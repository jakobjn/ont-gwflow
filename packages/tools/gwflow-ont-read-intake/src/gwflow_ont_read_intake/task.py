import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import PreparedRun, Run
from .parameters import FilterParameters
from .resources import Resources

RETAINED = {"reads": "reads.bam", "metrics": "metrics.json", "records": "records.json", "versions": "versions.json"}
RUNTIME = ("micromamba", "run", "-p", "/opt/conda/envs/runtime")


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


def samtools_command(image=None):
    """The command that runs samtools from this package's image outside a Task. Files go through its pipes only."""
    return ["apptainer", "--quiet", "exec", "--containall", "--env", "REF_PATH=/nonexistent,REF_CACHE=/nonexistent",
            str(_image(image)), *RUNTIME, "samtools"]


@task_template
def read_intake(
    *,
    run: Run | PreparedRun,
    parameters: FilterParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the reads of a run that reach the quality cut-off, after checking that the files hold what `validate` saw."""
    if not isinstance(run, (Run, PreparedRun)) or not isinstance(parameters, FilterParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected Run or PreparedRun, FilterParameters, and Resources")
    if isinstance(run, PreparedRun):
        task = Task(inputs=[run.reads])
        delivered, staged = run.reads, {"prepared.bam": run.reads}
        # The document that gwflow writes for a Logical input
        describe = [f"printf '%s\\n' {shlex.quote(json.dumps({'identity': run.identity, 'files': {'0': 'prepared.bam'}}))} > run.json"]
    else:
        task = Task(inputs=[])
        delivered = task.logical_input("run", identity=run.identity, metadata={},
                                       files={str(number): file.path for number, file in enumerate(run.files)})
        staged, describe = None, []
    target = task.target(
        "filter",
        inputs=[delivered],
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    # The same code reads the files here and in `validate`. As part of the tracked command, a change starts a new attempt.
    program = files(__package__).joinpath("records.py").read_text()
    arguments = ["run.json", str(float(parameters.min_read_quality)), str(resources.cores - 1)]
    target << "\n".join([
        "umask o=",  # Other users must not read the work files.
        *describe,
        f"samtools=$({shlex.join([*RUNTIME, 'samtools', '--version-only'])})",
        f"python=$({shlex.join([*RUNTIME, 'python', '-c', 'import platform; print(platform.python_version())'])})",
        """printf '{"python": "%s", "samtools": "%s"}\\n' "${python:?}" "${samtools%%+*}" > versions.json""",
        shlex.join([*RUNTIME, "python", "-Ic", program, *arguments]),
    ])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
