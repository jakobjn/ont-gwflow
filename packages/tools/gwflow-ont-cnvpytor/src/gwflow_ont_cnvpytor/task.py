import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import SexChromosomeReference
from .parameters import CnvpytorParameters
from .resources import Resources

RETAINED = {"calls": "calls.json", "table": "cnvpytor.tsv", "versions": "versions.json"}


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
def cnvpytor_calls(
    *,
    alignment: AlignedSample,
    karyotype: object,
    reference: SexChromosomeReference,
    parameters: CnvpytorParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the copy-number calls on chrX and chrY. The job reads the expected number of copies from the karyotype document."""
    if not isinstance(alignment, AlignedSample) or not isinstance(reference, SexChromosomeReference):
        raise TypeError("Expected AlignedSample and SexChromosomeReference")
    if not isinstance(parameters, CnvpytorParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected CnvpytorParameters and Resources")
    if not karyotype:
        raise ValueError("Provide the karyotype document of the sample")
    staged = {
        "alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "karyotype.json": karyotype,
        "genome.fa": reference.fasta, "genome.fa.fai": reference.fai, "par.bed": reference.par_regions,
    }
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "call",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("call.py").read_text()
    command = ["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps(asdict(parameters))]
    # A variant is a finding, so other users get no access to the files. The job log is open to them, so the messages go to a file.
    target << f"""umask o=
if ! {shlex.join(command)} > cnvpytor.log 2>&1; then
    echo "CNVpytor failed. Its messages can hold findings, so they are in cnvpytor.log in the work directory of this job." >&2
    exit 1
fi"""
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
