import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import AlignedSample

from .inputs import CYP21A2, ParakitReference, parakit_loci
from .parameters import ParakitParameters
from .resources import Resources

RETAINED = {"result": "result.json", "calls": "calls.tsv", "versions": "versions.json"}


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
def parakit(
    *,
    sample: AlignedSample,
    reference: ParakitReference,
    parameters: ParakitParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the known variants and the fusions of CYP21A2, and the calls behind it."""
    for value, kind in ((sample, AlignedSample), (reference, ParakitReference), (parameters, ParakitParameters), (resources, Resources)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}, not {type(value).__name__}")
    staged = {"sample.bam": sample.bam, "sample.bam.bai": sample.bai, "graph.gfa": reference.graph, "nodes.tsv": reference.nodes,
              "config.json": reference.config, "clinvar.tsv": reference.clinvar}
    task = Task(inputs=[*staged.values()])
    target = task.target("call", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=1, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": sample.key.partition(".")[0], "loci": [locus.record() for locus in parakit_loci()], "gene": CYP21A2}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("parakit.py").read_text()
    # Other users get no access to the files. The messages can hold findings, so they do not go to the job log, which is open to them.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > parakit.log 2>&1; then
    echo "The analysis of CYP21A2 failed. Its messages can hold findings, so they are in parakit.log in the work directory of this job." >&2
    exit 1
fi"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
