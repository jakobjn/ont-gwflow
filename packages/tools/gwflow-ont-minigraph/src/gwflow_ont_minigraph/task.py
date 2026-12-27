import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import SampleReads

from .inputs import GraphIndex
from .parameters import AlignParameters, IndexParameters
from .resources import Resources

# The longest node of the index. vg makes nodes of this length itself when it reads a GFA file for its own aligner.
NODE_LENGTH = 1024
# The retained files of `minigraph_index` by output name. The names are those of the fields of GraphIndex.
INDEX_FILES = {"xg": "graph.xg", "segments": "graph.segments.tsv", "contigs": "graph.contigs.tsv"}
# The commands that print the version of a tool.
VERSIONS = {
    "minigraph": "minigraph --version",
    "python": "python -c 'import platform; print(platform.python_version())'",
    "samtools": "samtools --version-only | sed 's/+.*//'",
    "vg": "vg version --slug | sed 's/^v//'",
}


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


def _text(name):
    return files(__package__).joinpath("jobs", name).read_text()


def _job(script, *args, tools):
    """Run a Bash script of this package in the environment of the image, and then write the versions of its tools.

    gwflow tracks only the command, so the command holds the text of the script. Python scripts are arguments of it.
    The first line keeps other users out of the work files.
    """
    versions = [f"{tool}=$({VERSIONS[tool]})" for tool in tools]
    form = ", ".join(f'"{tool}": "%s"' for tool in tools)
    values = " ".join(f'"${{{tool}:?}}"' for tool in tools)
    text = "\n".join(["umask o=", _text(script), *versions, f"printf '{{{form}}}\\n' {values} > versions.json"])
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", text,
                       script, *map(str, args)])


def _add_target(task, name, command, *, inputs, outputs, resources, image):
    """Run a command, and retain its outputs. `inputs` has the names of the files in the command, and `outputs` those of the results."""
    target = task.target(name, inputs=[*inputs.values()], stage_as=inputs, outputs=[*outputs.values()], cores=resources.cores,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    target << command
    for output, path in outputs.items():
        task.retain(output, source=target.output(path), path=path)


def _staged(reads):
    return {f"{run}.bam": ubam for run, ubam in reads.runs.items()}


def _check(*options):
    for value, kind in options:
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")


@task_template
def minigraph_index(
    *,
    gfa: object,
    fai: object,
    parameters: IndexParameters,
    resources: Resources = Resources(4, "64g", "04:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain what `gaf_projection` needs of an SV graph. One index serves every sample."""
    _check((parameters, IndexParameters), (resources, Resources))
    task = Task(inputs=[gfa, fai])
    _add_target(task, "index", _job("index.sh", _text("index.py"), parameters.contig_prefix, NODE_LENGTH, resources.cores,
                                    tools=["python", "vg"]),
                inputs={"graph.gfa": gfa, "genome.fa.fai": fai}, resources=resources, image=image,
                outputs=INDEX_FILES | {"versions": "versions.json"})
    return task


@task_template
def minigraph_align(
    *,
    reads: SampleReads,
    gfa: object,
    parameters: AlignParameters,
    resources: Resources = Resources(16, "64g", "48:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the alignment of all runs of a sample to an SV graph, and metrics of it."""
    _check((reads, SampleReads), (parameters, AlignParameters), (resources, Resources))
    task = Task(inputs=[*reads.runs.values(), gfa])
    _add_target(task, "align", _job("align.sh", _text("metrics.py"), resources.cores, parameters.preset, *reads.runs,
                                    tools=["minigraph", "python", "samtools"]),
                inputs=_staged(reads) | {"graph.gfa": gfa}, resources=resources, image=image,
                outputs={"gaf": "graph.gaf.gz", "metrics": "metrics.json", "versions": "versions.json"})
    return task


@task_template
def gaf_projection(
    *,
    reads: SampleReads,
    gaf: object,
    index: GraphIndex,
    fai: object,
    resources: Resources = Resources(16, "100g", "24:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the alignment of a sample to an SV graph as a sorted alignment on GRCh38. This is a pilot.

    `gaf` is what `minigraph_align` made of the same reads.
    """
    _check((reads, SampleReads), (index, GraphIndex), (resources, Resources))
    task = Task(inputs=[*reads.runs.values(), gaf, index.xg, index.segments, index.contigs, fai])
    _add_target(task, "project", _job("project.sh", _text("complete.py"), _text("restore.py"), resources.cores, reads.key,
                                      *reads.runs, tools=["python", "samtools", "vg"]),
                inputs=_staged(reads) | {"graph.gaf.gz": gaf, "graph.xg": index.xg, "graph.segments.tsv": index.segments,
                                         "graph.contigs.tsv": index.contigs, "genome.fa.fai": fai},
                outputs={"bam": "alignment.bam", "bai": "alignment.bam.bai", "metrics": "projection.json",
                         "versions": "versions.json"}, resources=resources, image=image)
    return task
