import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import CHROMOSOMES, GenotypeReference, OpenCalls, PangenomeIndex
from .parameters import GenotypeParameters, WindowParameters
from .resources import GenotypeResources, SplitResources, WindowResources

# The commands that print the version of a tool
VERSIONS = {
    "htslib": "bgzip --version | sed -n '1s/.* //p'",
    "pysam": "python -c 'import pysam; print(pysam.__version__)'",
    "python": "python -c 'import platform; print(platform.python_version())'",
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


def _expect(*values):
    """Each value is a record and the type that it must have."""
    for value, kind in values:
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", f"umask o=\n{script}"])


def _program(name, **options):
    """Bash that runs a program of this package. gwflow tracks only the command, so it holds the text of the program."""
    text = "\n".join(files(__package__).joinpath(f"{part}.py").read_text() for part in ("common", name))
    # A message of Python or of vg can hold a variant, so the messages stay in the work directory, closed to other users.
    return f"""python -Ic {shlex.quote(text)} {shlex.quote(json.dumps(options))} 2> {name}.log || {{
    if [ $? = 3 ]; then
        tail -n 1 {name}.log >&2
    else
        echo "A program failed. Its messages are in {name}.log in the work directory of this job." >&2
    fi
    exit 1
}}"""


def _versions(*tools):
    commands = "\n".join(f"{tool}=$({VERSIONS[tool]})" for tool in tools)
    form = ", ".join(f'"{tool}": "%s"' for tool in tools)
    return f"""{commands}
printf '{{{form}}}\\n' {" ".join(f'"${{{tool}:?}}"' for tool in tools)} > versions.json"""


@task_template
def choose_windows(
    *,
    calls: OpenCalls,
    reference: GenotypeReference,
    parameters: WindowParameters,
    resources: WindowResources = WindowResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the list of all calls that do not pass, with those that the graph is asked about, and how many regions are above the cap."""
    _expect((calls, OpenCalls), (reference, GenotypeReference), (parameters, WindowParameters), (resources, WindowResources))
    staged = {"calls.vcf.gz": calls.callset.vcf, "unresolved.bed.gz": calls.unresolved, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai}
    outputs = {"windows": "windows.tsv", "metrics": "metrics.json", "versions": "versions.json"}
    task = Task(inputs=[*staged.values()])
    target = task.target("choose", inputs=task.inputs, stage_as=staged, outputs=[*outputs.values()], cores=1, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    target << _command("\n".join([_program("windows", **asdict(parameters)), _versions("python", "pysam")]))
    for name, path in outputs.items():
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def split_graph(*, gbz: object, fai: object, resources: SplitResources = SplitResources(), image: str | Path | None = None) -> Task:
    """Retain the GRCh38 components of a graph once, with a marker for each absent chromosome."""
    _expect((resources, SplitResources))
    if not gbz or not fai:
        raise ValueError("Provide the pangenome graph and the index of the reference")
    staged = {"graph.gbz": gbz, "genome.fa.fai": fai}
    outputs = {name: f"graph.{name}.gbz" for name in CHROMOSOMES} | {"versions": "versions.json"}
    task = Task(inputs=[*staged.values()])
    target = task.target("split", inputs=task.inputs, stage_as=staged, outputs=[*outputs.values()], **asdict(resources), image=_image(image))
    program = _program("split", chromosomes=CHROMOSOMES, cores=resources.cores)
    target << _command("\n".join([program, _versions("python", "vg")]))
    for name, path in outputs.items():
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def graph_genotypes(
    *,
    windows: object,
    callset: object,
    alignment: AlignedSample,
    karyotype: object,
    reference: GenotypeReference,
    graph: PangenomeIndex,
    parameters: GenotypeParameters,
    resources: GenotypeResources = GenotypeResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain what a pangenome graph and the reads say about the calls that `choose_windows` chose.

    `callset` is the VCF file that has these calls, and `karyotype` is a karyotype document. The jobs are the same whatever the calls are.
    """
    _expect((alignment, AlignedSample), (reference, GenotypeReference), (graph, PangenomeIndex), (parameters, GenotypeParameters), (resources, GenotypeResources))
    if not windows or not callset or not karyotype:
        raise ValueError("Provide the list of windows, the callset, and the karyotype")
    image, chromosomes, options = _image(image), reference.chromosomes, asdict(parameters)
    max_window_reads = options.pop("max_window_reads")
    calls = {"windows.tsv": windows, "calls.vcf.gz": callset, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai}
    indexes = {"graph.gbz": graph.gbz, "graph.dist": graph.distances, "graph.longread.withzip.min": graph.minimizers, "graph.longread.zipcodes": graph.zipcodes}
    sample = {"karyotype.json": karyotype} | ({"par.bed": reference.par_regions} if reference.par_regions else {})
    if missing := [name for name in chromosomes if not graph.parts.get(name)]:
        raise ValueError(f"The index lacks graph parts for {', '.join(missing)}")
    task = Task(inputs=[*calls.values(), alignment.bam, alignment.bai, *sample.values(), *indexes.values(), *(graph.parts[name] for name in chromosomes)])

    def add(name, script, staged, outputs, *, cores=1, memory=resources.memory, walltime=resources.walltime):
        target = task.target(name, inputs=[*staged.values()], stage_as=staged, outputs=outputs, cores=cores, memory=memory, walltime=walltime, image=image)
        target << _command(script)
        return target

    placed = add(
        "map", _program("place", chromosomes=chromosomes, cores=resources.map_cores, max_window_reads=max_window_reads),
        calls | {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai} | indexes, [f"placed.{name}.gaf.gz" for name in chromosomes],
        cores=resources.map_cores, memory=resources.map_memory, walltime=resources.map_walltime)
    # One job for each chromosome of the reference, and each of them always writes its table. So the plan never depends on the calls.
    answers = {}
    for name in chromosomes:
        target = add(
            f"genotype_{name}", _program("genotype", chromosome=name, cores=resources.cores, **options),
            calls | sample | {"placed.gaf.gz": placed.output(f"placed.{name}.gaf.gz"), "graph.gbz": graph.parts[name]},
            [f"answers.{name}.tsv"], cores=resources.cores)
        answers[f"answers.{name}.tsv"] = target.output(f"answers.{name}.tsv")
    outputs = {"answers": "answers.tsv", "metrics": "metrics.json", "versions": "versions.json"}
    gather = add("gather", "\n".join([_program("gather", chromosomes=chromosomes), _versions("python", "pysam", "vg")]),
                 {"windows.tsv": windows} | answers, [*outputs.values()], memory="2g", walltime="00:30:00")
    for name, path in outputs.items():
        task.retain(name, source=gather.output(path), path=path)
    return task
