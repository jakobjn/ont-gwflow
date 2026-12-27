import json
import shlex
from collections.abc import Mapping
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import Callset

from .inputs import homozygosity_loci
from .parameters import HomozygosityParameters
from .resources import Resources

RETAINED = {"result": "result.json", "versions": "versions.json"}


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


@task_template
def homozygosity(
    *,
    callset: Callset,
    karyotype: object,
    cnvs: object,
    contigs: Mapping[str, int],
    parameters: HomozygosityParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the long stretches in which both copies of a chromosome are the same.

    `callset` is the merged callset, also if it has a phase. `karyotype` and `cnvs` are the documents of the sample, and `contigs` holds the length
    of each contig of the reference.
    """
    if not isinstance(callset, Callset) or not isinstance(parameters, HomozygosityParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected Callset, HomozygosityParameters, and Resources")
    if not karyotype or not cnvs:
        raise ValueError("Provide the karyotype and the CNV callset of the sample")
    loci = homozygosity_loci(contigs)
    if not loci:
        raise ValueError("The reference has none of chr1 to chr22 and chrX")
    staged = {"calls.vcf.gz": callset.vcf, "karyotype.json": karyotype, "cnvs.json": cnvs}
    task = Task(inputs=[*staged.values()])
    target = task.target("find", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=1, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": callset.key.partition(".")[0], "loci": [locus.record() for locus in loci]}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("homozygosity.py").read_text()
    # A long stretch can concern the whole family. So other users get no access to the files, and the messages do not go to the job log, which is open to them.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > homozygosity.log 2>&1; then
    echo "The comparison of the two copies failed. Its messages can hold findings, so they are in homozygosity.log in the work directory of this job." >&2
    exit 1
fi
bcftools=$(bcftools --version-only | sed 's/+.*//')
printf '{{"bcftools": "%s"}}\\n' "${{bcftools:?}}" > versions.json"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
