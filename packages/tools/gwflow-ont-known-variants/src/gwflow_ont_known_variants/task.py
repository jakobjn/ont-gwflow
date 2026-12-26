import json
import shlex
from dataclasses import asdict
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_integrated_callset import IntegratedCallset

from .inputs import Collections
from .parameters import MatchParameters
from .resources import Resources

RETAINED = {"summary": "known_variants.json", "lines": "known_variants.jsonl.gz", "versions": "versions.json"}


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


def _command(options):
    """Run the program in the environment of the image. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = ANNOTATION_PROGRAM + files(__package__).joinpath("compare.py").read_text()
    script = f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(options))} > compare.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 compare.log >&2
    else
        echo "A file could not be read. The messages are in compare.log in the work directory of this job." >&2
    fi
    exit 1
}}"""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def known_variants(
    *, callset: IntegratedCallset, collections: Collections, parameters: MatchParameters, resources: Resources = Resources(), image: str | Path | None = None
) -> Task:
    """Retain how often long-read and short-read collections have each variant of one sample, and what ClinVar says about it."""
    for record, kind in ((callset, IntegratedCallset), (collections, Collections), (parameters, MatchParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    staged = {"integrated.vcf.gz": callset.vcf} | collections.given
    task = Task(inputs=[*staged.values()])
    target = task.target("compare", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], **asdict(resources), image=_image(image))
    target << _command({"version": version("gwflow-ont-known-variants"), "given": [*collections.given], **asdict(parameters)})
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
