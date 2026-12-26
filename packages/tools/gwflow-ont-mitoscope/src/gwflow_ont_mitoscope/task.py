import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import AlignedSample

from .inputs import MitoscopeReference, mitoscope_loci
from .parameters import MitoscopeParameters
from .resources import Resources

RETAINED = {"result": "result.json", "vcf": "calls.vcf.gz", "tbi": "calls.vcf.gz.tbi", "versions": "versions.json"}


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
def mitoscope(
    *,
    sample: AlignedSample,
    reference: MitoscopeReference,
    parameters: MitoscopeParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the variants and the large deletions of the mitochondrial genome, and the callset behind it."""
    for value, kind in ((sample, AlignedSample), (reference, MitoscopeReference), (parameters, MitoscopeParameters), (resources, Resources)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}, not {type(value).__name__}")
    staged = {"sample.bam": sample.bam, "sample.bam.bai": sample.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai,
              "MT.fasta": reference.mitochondrial_fasta, "MT.kmc_pre": reference.kmers_pre, "MT.kmc_suf": reference.kmers_suf}
    task = Task(inputs=[*staged.values()])
    target = task.target("call", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=2, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": sample.key.partition(".")[0], "loci": [locus.record() for locus in mitoscope_loci()]}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("mitoscope.py").read_text()
    # A variant of the mitochondrial genome concerns the whole maternal line. So other users get no access to the files, and the messages do not go to the
    # job log, which is open to them.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > mitoscope.log 2>&1; then
    if [ -e wrong_reference ]; then
        echo "chrM of the genome is not the sequence that MitoScope's resources are made for. Check the reference bundle." >&2
    else
        echo "The analysis of the mitochondrial genome failed. Its messages can hold findings, so they are in mitoscope.log in the work directory of this job." >&2
    fi
    exit 1
fi"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
