import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import MergedCalls
from .parameters import TierParameters
from .resources import Resources

# The file in the work directory, and its name in the results
RETAINED = {"vcf": ("backbone.vcf.gz", "backbone.vcf.gz"), "tbi": ("backbone.vcf.gz.tbi", "backbone.vcf.gz.tbi"),
            "mosaic_vcf": ("mosaic_tiers.vcf.gz", "mosaic.vcf.gz"), "mosaic_tbi": ("mosaic_tiers.vcf.gz.tbi", "mosaic.vcf.gz.tbi"),
            "unresolved": ("unresolved.bed.gz", "unresolved.bed.gz"), "unresolved_tbi": ("unresolved.bed.gz.tbi", "unresolved.bed.gz.tbi"),
            "versions": ("versions.json", "versions.json")}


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
def support_tiers(
    *,
    calls: MergedCalls,
    parameters: TierParameters,
    graph_answers: object | None = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain one callset in which the filter of each variant is PASS or check, and a list of the regions with calls that do not pass.

    `graph_answers` is a table of `graph_genotypes` about the calls that do not pass without it. With it, some of them can.
    """
    if not isinstance(calls, MergedCalls) or not isinstance(parameters, TierParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected MergedCalls, TierParameters, and Resources")
    staged = {"merged.vcf.gz": calls.merged.vcf, "mosaic.vcf.gz": calls.mosaic.vcf, "cnvs.json": calls.cnvs}
    if graph_answers:
        staged["answers.tsv"] = graph_answers
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "judge",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[path for path, _ in RETAINED.values()],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    program = files(__package__).joinpath("tiers.py").read_text()
    options = json.dumps(asdict(parameters) | {"sample": calls.key.partition(".")[0], "graph_answers": bool(graph_answers)})
    # A message of Python can hold a variant, so the messages stay in the work directory, closed to other users.
    target << _command(f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(options)} 2> tiers.log || {{
    if [ $? = 3 ]; then
        tail -n 1 tiers.log >&2
    else
        echo "A file could not be read. The messages are in tiers.log in the work directory of this job." >&2
    fi
    exit 1
}}
{{ tabix --preset vcf backbone.vcf.gz && tabix --preset vcf mosaic_tiers.vcf.gz && tabix --preset bed unresolved.bed.gz; }} 2> index.log || {{
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}}
python=$(python -c 'import platform; print(platform.python_version())')
htslib=$(tabix --version | sed -n '1s/.* //p')
printf '{{"python": "%s", "htslib": "%s"}}\\n' "${{python:?}}" "${{htslib:?}}" > versions.json""")
    for name, (source, path) in RETAINED.items():
        task.retain(name, source=target.output(source), path=path)
    return task
