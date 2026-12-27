import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import SampleReads

from .inputs import ReferenceFasta, ReferenceIndex
from .parameters import AlignParameters, IndexParameters
from .resources import AlignResources, Resources

# The retained files of `minimap2_index` by output name.
INDEX_FILES = {"minimap2_index": "genome.mmi", "fai": "genome.fa.fai", "dict": "genome.dict"}
# The retained files of `minimap2_align` by output name. The first two are the files of an `AlignedSample`.
ALIGNMENT_FILES = {"bam": "alignment.bam", "bai": "alignment.bam.bai", "versions": "versions.json"}
# Each of these threads sorts up to 2 GB at a time, so their number limits the memory that sorting needs.
MAX_BAM_THREADS = 4

VERSIONS = """minimap2=$(minimap2 --version)
samtools=$(samtools --version-only)
printf '{"minimap2": "%s", "samtools": "%s"}\\n' "${minimap2:?}" "${samtools%%+*}" > versions.json"""
# Print the first read group of a header, with the sample key in SM.
READ_GROUP = r"""$1 == "@RG" && !found++ { gsub(/\tSM:[^\t]*/, ""); print $0 "\tSM:" sample }
END { if (!found) { print "reads.bam has no read group" > "/dev/stderr"; exit 1 } }"""
# Replace the @RG line of minimap2's header, which ends with the @PG line. Only the header goes through sed.
COMPLETE_HEADER = "{ sed -u -e '/^@RG/{r read_group.sam' -e 'd}' -e '/^@PG/q'; cat; }"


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
    contigs << _command(f"""samtools faidx genome.fa
samtools dict --uri genome.fa --output genome.dict genome.fa
{VERSIONS}""")

    for name, path in (INDEX_FILES | {"versions": "versions.json"}).items():
        target = index if name == "minimap2_index" else contigs
        task.retain(name, source=target.output(path), path=path)
    return task


def _align(run, sample, parameters, cores):
    """Align the reads of one run, and sort the result by position.

    Every record of a read gets all its tags. MM and ML describe the read as it was sequenced, and are valid only beside
    all its bases. So supplementary records are not cut (-Y), and secondary records, which have no bases, are left out.

    Every user of a compute node can read the arguments of its processes. So minimap2 is told only the ID of the read group,
    and the rest, which includes the sample ID, comes from a file. Other users cannot read that file or the alignment.
    """
    return f"""umask o=
samtools view --header-only reads.bam | awk -F '\\t' -v sample={shlex.quote(sample)} '{READ_GROUP}' > read_group.sam
read_group_id=$(sed -E 's/.*\\tID:([^\\t]*).*/\\1/' read_group.sam)
samtools view --uncompressed --remove-tag RG reads.bam |
samtools fastq -T '*' - |
minimap2 -a -x {parameters.preset} -t {cores} -R "@RG\\tID:$read_group_id" -y -Y --secondary=no genome.mmi - |
{COMPLETE_HEADER} |
samtools sort -@ {min(cores, MAX_BAM_THREADS)} -m 2G -l 1 -o {run}.bam -"""


@task_template
def minimap2_align(
    *,
    reads: SampleReads,
    index: ReferenceIndex,
    parameters: AlignParameters,
    resources: AlignResources = AlignResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain one sorted and indexed alignment of a sample, with one read group for each run."""
    if not isinstance(reads, SampleReads) or not isinstance(index, ReferenceIndex):
        raise TypeError("Expected SampleReads and ReferenceIndex")
    if not isinstance(parameters, AlignParameters) or not isinstance(resources, AlignResources):
        raise TypeError("Expected AlignParameters and AlignResources")
    if index.preset != parameters.preset:
        raise ValueError(f"The index was built with the preset {index.preset}, so it cannot align with {parameters.preset}")
    task = Task(inputs=[*reads.runs.values(), index.mmi])
    options = {"image": _image(image), "walltime": resources.walltime}

    sorted_runs = []
    for run, bam in reads.runs.items():
        align = task.target(f"align_{run}", inputs=[bam, index.mmi], stage_as={"reads.bam": bam, "genome.mmi": index.mmi},
                            outputs=[f"{run}.bam"], cores=resources.cores, memory=resources.memory, **options)
        align << _command(_align(run, reads.key, parameters, resources.cores))
        sorted_runs.append(align.output(f"{run}.bam"))

    cores = min(resources.cores, MAX_BAM_THREADS)
    bams = " ".join(f"{run}.bam" for run in reads.runs)
    merge = task.target("merge", inputs=sorted_runs, outputs=[*ALIGNMENT_FILES.values()], cores=cores, memory="1g", **options)
    # The seed fixes the suffixes that keep the @PG lines of several runs apart.
    merge << _command(f"""umask o=
samtools merge -s 1 -@ {cores - 1} --write-index -o alignment.bam##idx##alignment.bam.bai {bams}
{VERSIONS}""")
    for name, path in ALIGNMENT_FILES.items():
        task.retain(name, source=merge.output(path), path=path)
    return task
