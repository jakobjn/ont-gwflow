import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .parameters import QdnaseqParameters
from .resources import Resources

RETAINED = {"calls": "calls.json", "bins": "bins.tsv.gz", "versions": "versions.json"}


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
def qdnaseq_calls(
    *,
    alignment: AlignedSample,
    bins: object,
    parameters: QdnaseqParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the copy-number calls on chr1 to chr22. The file with bins decides their size."""
    if not isinstance(alignment, AlignedSample) or not isinstance(parameters, QdnaseqParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected AlignedSample, QdnaseqParameters, and Resources")
    if not bins:
        raise ValueError("Provide the annotated bins of QDNAseq")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "bins.rda": bins}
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
    program = files(__package__).joinpath("call.R").read_text()
    # A variant is a finding, so other users get no access to the files.
    script = f"""umask o=
cat > call.R <<'END_OF_PROGRAM'
{program}END_OF_PROGRAM
status=0
Rscript --vanilla call.R {shlex.quote(json.dumps(asdict(parameters)))} 2> messages.txt || status=$?
cat messages.txt >&2
# R reports success for a damaged alignment, and counts the reads before the damage.
if grep -qE '^\\[E::|EOF marker is absent' messages.txt; then
    echo "QDNAseq could not read the whole alignment" >&2
    exit 1
fi
exit $status"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
