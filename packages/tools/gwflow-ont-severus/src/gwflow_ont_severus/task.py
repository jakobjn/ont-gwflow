import json
import shlex
from collections.abc import Mapping
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import AlignedSample, Callset

from .inputs import rearrangement_loci
from .parameters import SeverusParameters
from .resources import Resources

RETAINED = {"result": "result.json", "calls": "severus.vcf", "clusters": "clusters.tsv", "versions": "versions.json"}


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
def severus(
    *,
    alignment: AlignedSample,
    callset: Callset,
    tandem_repeats: object,
    contigs: Mapping[str, int],
    parameters: SeverusParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the inversions, translocations, and complex rearrangements of a sample, and the calls of Severus.

    `callset` is the merged callset, and each finding says whether it has the same event. `tandem_repeats` is the sorted BED file that Severus publishes for the
    reference, and `contigs` holds the length of each contig.
    """
    for value, kind in ((alignment, AlignedSample), (callset, Callset), (parameters, SeverusParameters), (resources, Resources)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if alignment.key != callset.key:
        raise ValueError(f"The alignment is of {alignment.key}, and the callset of {callset.key}")
    if not tandem_repeats:
        raise ValueError("Provide the tandem repeats of the reference")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "calls.vcf.gz": callset.vcf, "repeats.bed": tandem_repeats}
    task = Task(inputs=[*staged.values()])
    target = task.target("call", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=resources.cores, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": alignment.key.partition(".")[0], "loci": [locus.record() for locus in rearrangement_loci(contigs)], "cores": resources.cores}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("rearrangements.py").read_text()
    # A rearrangement is a finding. So other users get no access to the files, and the messages do not go to the job log, which is open to them.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > severus.log 2>&1; then
    echo "The search for rearrangements failed. Its messages can hold findings, so they are in severus.log in the work directory of this job." >&2
    exit 1
fi
severus=$(severus --version)
printf '{{"severus": "%s"}}\\n' "${{severus:?}}" > versions.json"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
