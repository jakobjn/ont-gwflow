import json
import shlex
from dataclasses import asdict, fields
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import Reference, SvCallsets
from .parameters import ConsensusParameters
from .resources import Resources

RETAINED = {"vcf": "consensus.vcf.gz", "tbi": "consensus.vcf.gz.tbi", "raw_calls": "raw_calls.tsv", "versions": "versions.json"}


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
def sv_consensus(
    *,
    callsets: SvCallsets,
    alignment: AlignedSample,
    reference: Reference,
    karyotype: object,
    parameters: ConsensusParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain one callset that names the callers of each structural variant, and a table with every call of every caller.

    `karyotype` is a karyotype document. The job reads it, and expects one copy of chrX and chrY, apart from the pseudoautosomal regions,
    if the sample has one of each.
    """
    if not isinstance(callsets, SvCallsets) or not isinstance(alignment, AlignedSample) or not isinstance(reference, Reference):
        raise TypeError("Expected SvCallsets, AlignedSample, and Reference")
    if not isinstance(parameters, ConsensusParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected ConsensusParameters and Resources")
    if callsets.key != alignment.key:
        raise ValueError(f"The callsets are of {callsets.key}, and the alignment is of {alignment.key}")
    if not karyotype:
        raise ValueError("Provide the karyotype document of the sample")
    staged = {f"{field.name}.vcf.gz": getattr(callsets, field.name).vcf for field in fields(callsets)}
    staged |= {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai,
               "karyotype.json": karyotype}
    if reference.par_regions:
        staged["par.bed"] = reference.par_regions
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "combine",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("combine.py").read_text()
    options = json.dumps(asdict(parameters) | {"sample": alignment.key.partition(".")[0], "cores": resources.cores})
    # The messages of the programs name variants and genotypes, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(options)} 2> consensus.log || {{
    if [ $? = 3 ]; then
        tail -n 1 consensus.log >&2
    else
        echo "Truvari or kanpig failed, or a file could not be read. The messages are in consensus.log in the work directory of this job." >&2
    fi
    exit 1
}}
bgzip consensus.vcf
tabix --preset vcf {RETAINED['vcf']} 2> index.log || {{
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}}
truvari=$(truvari version | sed 's/.* v//')
kanpig=$(kanpig --version | sed 's/.* //')
htslib=$(tabix --version | sed -n '1s/.* //p')
printf '{{"truvari": "%s", "kanpig": "%s", "htslib": "%s"}}\\n' "${{truvari:?}}" "${{kanpig:?}}" "${{htslib:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
