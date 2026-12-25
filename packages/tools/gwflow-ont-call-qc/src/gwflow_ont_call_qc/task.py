import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import SampleCalls
from .parameters import CountParameters
from .resources import Resources

# The name of each input in the work directory
STAGED = {
    "deepvariant_vcf": "deepvariant.vcf.gz", "deepvariant_gvcf": "deepvariant.g.vcf.gz", "longcalld_small_vcf": "longcalld.vcf.gz",
    "longcalld_mosaic_vcf": "mosaic.vcf.gz", "sv_vcf": "sv.vcf.gz", "cnvs": "cnvs.json",
}
RETAINED = {"metrics": "metrics.json", "versions": "versions.json"}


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
def count_calls(
    *,
    calls: SampleCalls,
    karyotype: object,
    fai: object,
    par_regions: object | None = None,
    parameters: CountParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a QC metrics document with the counts and ratios of all callsets of a sample. The README defines each metric.

    `karyotype` is a karyotype document, and `fai` the index of the reference, which names the chromosomes that need SNVs. Without
    `par_regions`, a BED file with the pseudoautosomal regions, nothing is measured on chrX.
    """
    if not isinstance(calls, SampleCalls) or not isinstance(parameters, CountParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected SampleCalls, CountParameters, and Resources")
    if not karyotype or not fai:
        raise ValueError("Provide the karyotype document of the sample, and the index of the reference")
    staged = {name: getattr(calls, field) for field, name in STAGED.items()} | {"karyotype.json": karyotype, "genome.fa.fai": fai}
    if par_regions:
        staged["par.bed"] = par_regions
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "count",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=2,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("count.py").read_text()
    command = ["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps(asdict(parameters))]
    # The counts describe a person, so other users get no access to the files. The job log is open to them, so the messages go to a file.
    target << f"""umask o=
if ! {shlex.join(command)} > count.log 2>&1; then
    echo "The count failed. Its messages can describe the sample, so they are in count.log in the work directory of this job." >&2
    exit 1
fi"""
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
