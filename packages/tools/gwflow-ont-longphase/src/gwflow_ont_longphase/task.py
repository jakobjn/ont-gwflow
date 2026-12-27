import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample, Callset

from .inputs import Annotation, Reference
from .parameters import PhaseParameters
from .resources import HaplotagResources, PhaseResources

PHASED = {"vcf": "phased.vcf.gz", "tbi": "phased.vcf.gz.tbi", "blocks": "blocks.bed", "genes": "genes.tsv", "metrics": "metrics.json", "versions": "versions.json"}
HAPLOTAGGED = {"bam": "haplotagged.bam", "bai": "haplotagged.bam.bai", "metrics": "metrics.json", "versions": "versions.json"}
INDEX = """tabix --preset vcf phased.vcf.gz 2> index.log || {
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}"""
VERSIONS = """longphase=$(longphase --version | sed -n 's/^LongPhase Ver //p')
samtools=$(samtools --version | sed -n '1s/.* //p')
printf '{"longphase": "%s", "samtools": "%s"}\\n' "${longphase:?}" "${samtools:?}" > versions.json"""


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


def _same_sample(callset, alignment):
    if callset.key != alignment.key:
        raise ValueError(f"The callset and the alignment are of different samples: {callset.key}, {alignment.key}")


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", f"umask o=\n{script}"])


def _program(name, **options):
    """Bash that runs a program of this package. gwflow tracks only the command, so it holds the text of the program."""
    text = "\n".join(files(__package__).joinpath(f"{part}.py").read_text() for part in ("common", name))
    # A message of Python can hold a variant, so the messages stay in the work directory, closed to other users.
    return f"""python -Ic {shlex.quote(text)} {shlex.quote(json.dumps(options))} 2> {name}_program.log || {{
    if [ $? = 3 ]; then
        tail -n 1 {name}_program.log >&2
    else
        echo "A program failed. Its messages are in {name}_program.log in the work directory of this job." >&2
    fi
    exit 1
}}"""


@task_template
def longphase_phase(
    *,
    callset: Callset,
    alignment: AlignedSample,
    karyotype: object,
    reference: Reference,
    annotation: Annotation,
    parameters: PhaseParameters,
    resources: PhaseResources = PhaseResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the callset with the phase of its small and structural variants, the phase blocks, and how completely each gene is phased.

    `callset` is the one that `support_tiers` writes, and `karyotype` is a karyotype document. The methylation comes from the tags of the alignment.
    """
    _expect((callset, Callset), (alignment, AlignedSample), (reference, Reference), (annotation, Annotation), (parameters, PhaseParameters), (resources, PhaseResources))
    _same_sample(callset, alignment)
    if not karyotype:
        raise ValueError("Provide the karyotype")
    image = _image(image)
    reads = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai}
    staged = reads | {"calls.vcf.gz": callset.vcf, "karyotype.json": karyotype, "genes.gff3.gz": annotation.genes} | (
        {"par.bed": annotation.par_regions} if annotation.par_regions else {})
    task = Task(inputs=[*staged.values()])
    if parameters.use_methylation:
        target = task.target("methylation", inputs=[*reads.values()], stage_as=reads, outputs=["methylation.vcf.gz"], cores=resources.methylation_cores,
                             memory=resources.methylation_memory, walltime=resources.methylation_walltime, image=image)
        # LongPhase succeeds even if it cannot read all of the alignment. Only messages of HTSlib show that. Its file lists the names of all reads at a place.
        target << _command(f"""if ! longphase modcall -b alignment.bam -r genome.fa -t {resources.methylation_cores} -o methylation > modcall.log 2>&1 ||
    grep -q -e '^\\[E::' -e 'EOF marker is absent' modcall.log
then
    echo "LongPhase modcall failed, or could not read the whole alignment. Its messages are in modcall.log in the work directory of this job." >&2
    exit 1
fi
bgzip --threads {resources.methylation_cores} methylation.vcf""")
        staged["methylation.vcf.gz"] = target.output("methylation.vcf.gz")
    target = task.target("phase", inputs=[*staged.values()], stage_as=staged, outputs=[*PHASED.values()], cores=resources.cores, memory=resources.memory,
                         walltime=resources.walltime, image=image)
    options = asdict(parameters) | {"sample": callset.key.partition(".")[0], "cores": resources.cores}
    target << _command("\n".join([_program("phase", **options), INDEX, VERSIONS]))
    for name, path in PHASED.items():
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def longphase_haplotag(
    *,
    callset: Callset,
    alignment: AlignedSample,
    reference: Reference,
    resources: HaplotagResources = HaplotagResources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a second copy of the alignment in which the reads have the tags HP and PS, the haplotype and its phase block.

    `callset` is the one that `longphase_phase` retains. Every other tag stays, also those of the methylation.
    """
    _expect((callset, Callset), (alignment, AlignedSample), (reference, Reference), (resources, HaplotagResources))
    _same_sample(callset, alignment)
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai,
              "phased.vcf.gz": callset.vcf}
    task = Task(inputs=[*staged.values()])
    target = task.target("haplotag", inputs=task.inputs, stage_as=staged, outputs=[*HAPLOTAGGED.values()], cores=resources.cores, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    target << _command("\n".join([_program("haplotag", sample=callset.key.partition(".")[0], cores=resources.cores), VERSIONS]))
    for name, path in HAPLOTAGGED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
