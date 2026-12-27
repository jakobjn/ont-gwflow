import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import VCFS, Callsets, Reference
from .parameters import MergeParameters
from .resources import Resources

RETAINED = {"vcf": "merged.vcf.gz", "tbi": "merged.vcf.gz.tbi", "mosaic_vcf": "mosaic.vcf.gz", "mosaic_tbi": "mosaic.vcf.gz.tbi",
            "calls": "calls.tsv.gz", "versions": "versions.json"}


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
def merge_callsets(
    *,
    callsets: Callsets,
    reference: Reference,
    karyotype: object,
    parameters: MergeParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain one callset that names the callers of each variant, the mosaic variants, and a table with what became of every input record.

    `karyotype` is a karyotype document. The job reads it, and expects one copy of chrX and chrY, apart from the pseudoautosomal regions,
    if the sample has one of each.
    """
    if not isinstance(callsets, Callsets) or not isinstance(reference, Reference):
        raise TypeError("Expected Callsets and Reference")
    if not isinstance(parameters, MergeParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected MergeParameters and Resources")
    if not karyotype:
        raise ValueError("Provide the karyotype document of the sample")
    staged = {f"{name}.vcf.gz": getattr(callsets, name).vcf for name in VCFS} | {f"{name}.vcf.gz.tbi": getattr(callsets, name).tbi for name in VCFS}
    staged |= {"raw_calls.tsv": callsets.raw_calls, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai,
               "repeats.bed": reference.tandem_repeats, "karyotype.json": karyotype}
    if reference.par_regions:
        staged["par.bed"] = reference.par_regions
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "merge",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("merge.py").read_text()
    options = json.dumps(asdict(parameters) | {"sample": callsets.key.partition(".")[0], "cores": resources.cores})
    # The messages of the programs can name variants and genotypes, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(options)} 2> merge.log || {{
    if [ $? = 3 ]; then
        tail -n 1 merge.log >&2
    else
        echo "Aardvark failed, or a file could not be read. The messages are in merge.log in the work directory of this job." >&2
    fi
    exit 1
}}
{{ tabix --preset vcf {RETAINED['vcf']} && tabix --preset vcf {RETAINED['mosaic_vcf']}; }} 2> index.log || {{
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}}
aardvark=$(aardvark --version | sed 's/.* //')
htslib=$(tabix --version | sed -n '1s/.* //p')
printf '{{"aardvark": "%s", "htslib": "%s"}}\\n' "${{aardvark:?}}" "${{htslib:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
