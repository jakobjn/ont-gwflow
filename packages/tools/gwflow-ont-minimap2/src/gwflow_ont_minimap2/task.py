import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import ReferenceFasta
from .parameters import IndexParameters
from .resources import Resources

# The retained files of `minimap2_index` by output name.
INDEX_FILES = {"minimap2_index": "genome.mmi", "fai": "genome.fa.fai", "dict": "genome.dict"}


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


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def minimap2_index(
    *,
    reference: ReferenceFasta,
    parameters: IndexParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the minimap2 index of a reference, with its samtools FASTA index and sequence dictionary."""
    if not isinstance(reference, ReferenceFasta) or not isinstance(parameters, IndexParameters):
        raise TypeError("Expected ReferenceFasta and IndexParameters")
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    task = Task(inputs=[reference.fasta])
    options = {"inputs": task.inputs, "stage_as": {"genome.fa": reference.fasta}, "image": _image(image),
               "walltime": resources.walltime}

    index = task.target("index", outputs=["genome.mmi"], cores=resources.cores, memory=resources.memory, **options)
    index << _command(f"minimap2 -x {parameters.preset} -t {resources.cores} -d genome.mmi genome.fa")

    contigs = task.target("contigs", outputs=["genome.fa.fai", "genome.dict", "versions.json"],
                          cores=1, memory="1g", **options)
    # Without --uri, the dictionary would name the private work directory of this job.
    contigs << _command("""samtools faidx genome.fa
samtools dict --uri genome.fa --output genome.dict genome.fa
minimap2=$(minimap2 --version)
samtools=$(samtools --version-only)
printf '{"minimap2": "%s", "samtools": "%s"}\\n' "$minimap2" "${samtools%%+*}" > versions.json""")

    for name, path in (INDEX_FILES | {"versions": "versions.json"}).items():
        target = index if name == "minimap2_index" else contigs
        task.retain(name, source=target.output(path), path=path)
    return task
