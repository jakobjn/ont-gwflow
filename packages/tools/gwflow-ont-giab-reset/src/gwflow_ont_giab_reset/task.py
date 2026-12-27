import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import GenomeRuns, Reference
from .parameters import DepthParameters
from .resources import Resources

# `samtools reset` removes NM, MD, AS, SA, and the like itself. These are the other tags of minimap2, and those of haplotyping tools.
ALIGNMENT_TAGS = "tp,cm,s1,s2,de,rl,nn,ms,cs,HP,PS,PC"
# This line stays in the header of every file that is made from the reads.
MARK = "@PG\tID:gwflow-ont-giab-reset\tPN:gwflow-ont-giab-reset\tDS:Taken from an alignment and downsampled for the benchmark. Never for a patient."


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
def giab_reads(
    *,
    genome: GenomeRuns,
    reference: Reference,
    parameters: DepthParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the reads of published alignments of one genome as unaligned reads, downsampled to one depth. Only for a benchmark."""
    if not isinstance(genome, GenomeRuns) or not isinstance(reference, Reference):
        raise TypeError("Expected GenomeRuns and Reference")
    if not isinstance(parameters, DepthParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected DepthParameters and Resources")
    task = Task(inputs=[reference.fasta])
    options = {"cores": resources.cores, "memory": resources.memory, "walltime": resources.walltime, "image": _image(image)}
    threads = resources.cores - 1

    unaligned = []
    for key, run in genome.runs.items():
        published = task.logical_input(key, identity={"run_id": run.run_id, "checksum": run.checksum}, metadata={}, files={"bam": run.path})
        reset = task.target(f"reset_{key}", inputs=[published], outputs=[f"{key}.unaligned.bam"], **options)
        algorithm, digits = run.checksum.split(":")
        reset << _command(f"""umask o=
published=$(python -c 'import json, sys; print(json.load(open(sys.argv[1]))["files"]["bam"])' {key}.json)
found=$({algorithm}sum "$published")
if [[ ${{found%% *}} != {digits} ]]; then
    echo "Run {key} has the checksum {algorithm}:${{found%% *}}, but the published file has {run.checksum}." >&2
    exit 1
fi
# With threads, `samtools reset` 1.25 can wait forever for the rest of a file that was cut off.
samtools quickcheck "$published"
reset() {{ samtools reset --threads {threads} --remove-tag {ALIGNMENT_TAGS} --output-fmt BAM "$1"; }}
samtools view --header-only --bam "$published" > header.bam
{{ reset header.bam | samtools view --header-only --no-PG -; echo {shlex.quote(MARK)}; }} > header.sam
reset "$published" | samtools reheader --no-PG header.sam - > {key}.unaligned.bam""")
        unaligned.append(reset.output(f"{key}.unaligned.bam"))

    retained = {f"reads_{key}": f"{key}.bam" for key in genome.runs} | {"depth": "depth.json", "versions": "versions.json"}
    downsample = task.target("downsample", inputs=[*unaligned, reference.fasta], stage_as={"genome.fa": reference.fasta},
                             outputs=[*retained.values()], **options)
    program = files(__package__).joinpath("downsample.py").read_text()
    arguments = [float(parameters.depth), parameters.seed, float(parameters.min_read_quality), threads, *genome.runs]
    downsample << _command(f"""umask o=
{shlex.join(["python", "-Ic", program, *map(str, arguments)])}
python=$(python -c 'import platform; print(platform.python_version())')
samtools=$(samtools --version-only | sed 's/+.*//')
printf '{{"python": "%s", "samtools": "%s"}}\\n' "${{python:?}}" "${{samtools:?}}" > versions.json""")
    for name, path in retained.items():
        task.retain(name, source=downsample.output(path), path=path)
    return task
