import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import Run
from .resources import Resources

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
def read_intake(*, run: Run, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Check that the delivered files of a run still hold the reads that `validate` saw."""
    if not isinstance(run, Run) or not isinstance(resources, Resources):
        raise TypeError("Expected Run and Resources")
    task = Task(inputs=[])
    delivered = task.logical_input("run", identity=run.identity, metadata={},
                                   files={str(number): file.path for number, file in enumerate(run.files)})
    target = task.target(
        "verify",
        inputs=[delivered],
        outputs=["records.json", "versions.json"],
        cores=2,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    # The same code reads the files here and in `validate`. As part of the tracked command, a change starts a new attempt.
    program = files(__package__).joinpath("records.py").read_text()
    target << "\n".join([
        f"samtools=$({shlex.join([*RUNTIME, 'samtools', '--version-only'])})",
        f"python=$({shlex.join([*RUNTIME, 'python', '-c', 'import platform; print(platform.python_version())'])})",
        """printf '{"python": "%s", "samtools": "%s"}\\n' "$python" "${samtools%%+*}" > versions.json""",
        f"{shlex.join([*RUNTIME, 'python', '-Ic', program, 'run.json'])} > records.json",
    ])
    task.retain("records", source=target.output("records.json"), path="records.json")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task
