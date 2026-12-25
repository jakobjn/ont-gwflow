import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import Callset

from .inputs import BinDepths
from .parameters import SpectreParameters
from .resources import Resources

RETAINED = {"calls": "calls.json", "vcf": "spectre.vcf", "bed": "spectre.bed", "versions": "versions.json"}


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
def spectre_calls(
    *,
    depths: BinDepths,
    small_variants: Callset,
    fasta: object,
    fai: object,
    parameters: SpectreParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the large copy-number calls on chr1 to chr22 of GRCh38. `depths` must have bins of the size in `parameters`."""
    if not isinstance(depths, BinDepths) or not isinstance(small_variants, Callset):
        raise TypeError("Expected BinDepths and Callset")
    if not isinstance(parameters, SpectreParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected SpectreParameters and Resources")
    if not fasta or not fai:
        raise ValueError("Provide a FASTA file and its index")
    staged = {
        "depth/depth.regions.bed.gz": depths.bed, "depth/depth.mosdepth.summary.txt": depths.summary, "genome.fa": fasta, "genome.fa.fai": fai,
        "small_variants.vcf.gz": small_variants.vcf, "small_variants.vcf.gz.tbi": small_variants.tbi,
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
if ! {shlex.join(command)} > spectre.log 2>&1; then
    echo "Spectre failed. Its messages can hold findings, so they are in spectre.log in the work directory of this job." >&2
    exit 1
fi"""
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
