import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import SampleReads

from .inputs import GraphReference, SamplingInputs
from .parameters import SamplingParameters
from .resources import CountResources, Resources

# vg does not report a haplotype index and counts of different k-mer lengths, although they cannot match. So there is one setting.
KMER_LENGTH = 29
# The commands that print the version of a tool. KMC only has a line above its options, which ends in a date.
VERSIONS = {
    "kmc": "kmc | sed -nE '1s/.* ver\\. ([^ ]+).*/\\1/p'",
    "samtools": "samtools --version-only | sed 's/+.*//'",
    "vg": "vg version --slug | sed 's/^v//'",
}


def _map_indexes(graph):
    """The indexes that the aligner needs of GRAPH.gbz, by output name. `vg autoindex` gives them these names."""
    return {"distances": f"{graph}.dist", "minimizers": f"{graph}.longread.withzip.min", "zipcodes": f"{graph}.longread.zipcodes"}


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


def _expect(*values):
    """Each value is a record and the type that it must have."""
    for value, kind in values:
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")


def _report(tools):
    """Bash that writes the versions of tools to versions.json."""
    commands = [f"{tool}=$({VERSIONS[tool]})" for tool in tools]
    form = ", ".join(f'"{tool}": "%s"' for tool in tools)
    values = " ".join(f'"${{{tool}:?}}"' for tool in tools)
    return "\n".join([*commands, f"printf '{{{form}}}\\n' {values} > versions.json"])


def _staged(reads):
    return {f"{run}.bam": ubam for run, ubam in reads.runs.items()}


def _add_target(task, name, scripts, *args, inputs, outputs, resources, image, tools=()):
    """Run scripts of this package as one Bash script. `inputs` and `outputs` have the names of the files in the scripts."""
    target = task.target(name, inputs=[*inputs.values()], stage_as=inputs, outputs=outputs, cores=resources.cores,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    # gwflow tracks only the command, so it holds the text of the scripts. The first line keeps other users out of the work files.
    parts = ["umask o=", *(files(__package__).joinpath(script).read_text() for script in scripts)]
    if tools:
        parts.append(_report(tools))
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime",
                          "bash", "-euo", "pipefail", "-c", "\n".join(parts), name, *map(str, args)])
    return target


def _retain_from(task, name, scripts, *args, outputs, **options):
    """Add the target that makes all Retained outputs of a Task. `outputs` holds each file by its output name."""
    target = _add_target(task, name, scripts, *args, outputs=[*outputs.values()], **options)
    for output, path in outputs.items():
        task.retain(output, source=target.output(path), path=path)
    return task


@task_template
def vg_index(
    *,
    graph: GraphReference,
    resources: Resources = Resources(16, "200g", "24:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the haplotype index of a graph, which `vg_haplotypes` needs, and a list of the samples in the graph.

    One index serves every sample that is aligned.
    """
    _expect((graph, GraphReference), (resources, Resources))
    return _retain_from(
        Task(inputs=[graph.gbz, graph.fai]), "index", ["contigs.sh", "index.sh"], resources.cores, KMER_LENGTH, tools=["vg"],
        inputs={"graph.gbz": graph.gbz, "genome.fa.fai": graph.fai},
        outputs={"haplotype_index": "graph.hapl", "samples": "samples.tsv", "versions": "versions.json"}, resources=resources, image=image,
    )


@task_template
def giraffe_index(
    *,
    graph: GraphReference,
    resources: Resources = Resources(16, "200g", "24:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the indexes with which `vg giraffe` aligns long reads to a graph as it is, without sampling its haplotypes.

    One set serves every sample. `giraffe_surject` makes its own, because each sample has another graph there.
    """
    _expect((graph, GraphReference), (resources, Resources))
    return _retain_from(
        Task(inputs=[graph.gbz, graph.fai]), "index", ["contigs.sh", "map_index.sh"], resources.cores, "graph", tools=["vg"],
        inputs={"graph.gbz": graph.gbz, "genome.fa.fai": graph.fai},
        outputs=_map_indexes("graph") | {"versions": "versions.json"}, resources=resources, image=image,
    )


@task_template
def kmc_count(
    *,
    reads: SampleReads,
    resources: CountResources = CountResources(8, "40g", "08:00:00", kmc_memory=32),
    image: str | Path | None = None,
) -> Task:
    """Retain the k-mer counts of all runs of a sample."""
    _expect((reads, SampleReads), (resources, CountResources))
    return _retain_from(
        Task(inputs=[*reads.runs.values()]), "count", ["count.sh"], resources.cores, KMER_LENGTH, resources.kmc_memory, *reads.runs,
        tools=["kmc", "samtools"], inputs=_staged(reads),
        outputs={"kmers": "kmers.kff", "versions": "versions.json"}, resources=resources, image=image,
    )


@task_template
def vg_haplotypes(
    *,
    inputs: SamplingInputs,
    parameters: SamplingParameters,
    resources: Resources = Resources(16, "100g", "04:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the personalized graph of a sample: GRCh38 and the haplotypes that fit its k-mers best."""
    _expect((inputs, SamplingInputs), (parameters, SamplingParameters), (resources, Resources))
    return _retain_from(
        Task(inputs=[inputs.gbz, inputs.haplotype_index, inputs.kmers]), "sample", ["sample.sh"],
        resources.cores, parameters.num_haplotypes, tools=["vg"],
        inputs={"graph.gbz": inputs.gbz, "graph.hapl": inputs.haplotype_index, "kmers.kff": inputs.kmers},
        outputs={"graph": "sampled.gbz", "versions": "versions.json"}, resources=resources, image=image,
    )


@task_template
def giraffe_surject(
    *,
    reads: SampleReads,
    graph: GraphReference,
    resources: Resources = Resources(16, "100g", "48:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain one sorted alignment on GRCh38 of all runs of a sample, and its index. The reads are mapped to the graph."""
    _expect((reads, SampleReads), (graph, GraphReference), (resources, Resources))
    task = Task(inputs=[*reads.runs.values(), graph.gbz, graph.fai])
    reference = {"sampled.gbz": graph.gbz, "genome.fa.fai": graph.fai}
    options = {"resources": resources, "image": image}
    indexes = [*_map_indexes("sampled").values()]
    index = _add_target(task, "index", ["contigs.sh", "map_index.sh"], resources.cores, "sampled", inputs=reference, outputs=indexes, **options)
    return _retain_from(
        task, "map", ["map.sh"], resources.cores, reads.key, *reads.runs, tools=["samtools", "vg"],
        inputs=_staged(reads) | reference | {name: index.output(name) for name in indexes},
        outputs={"bam": "alignment.bam", "bai": "alignment.bam.bai", "versions": "versions.json"}, **options,
    )
