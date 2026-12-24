import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .parameters import DepthParameters
from .resources import Resources

RETAINED = {"windows": "depth.regions.bed.gz", "metrics": "metrics.json", "versions": "versions.json"}
# The mean depth of the windows on chr1 to chr22, where a long window counts more than a short one.
MEAN_DEPTH = r"""$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ { length_ = $3 - $2; bases += length_; depth += length_ * $NF }
END {
    if (!bases) { print "windows.bed has no window on chr1 to chr22" > "/dev/stderr"; exit 1 }
    printf "{\"schema_version\": 1, \"metrics\": [{\"metric\": \"mean_depth\", \"value\": %.2f, \"reason\": null}]}\n", depth / bases
}"""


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
def mosdepth_windows(
    *,
    alignment: AlignedSample,
    windows: object,
    parameters: DepthParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the mean depth of each window of a BED file, and of all its windows on autosomes together."""
    if not isinstance(alignment, AlignedSample) or not isinstance(parameters, DepthParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected AlignedSample, DepthParameters, and Resources")
    if not windows:
        raise ValueError("Provide a BED file with windows")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "windows.bed": windows}
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "depth",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    # The depth of chrX and chrY shows a finding, so other users get no access to the files.
    target << _command(f"""umask o=
mosdepth --threads {resources.cores - 1} --no-per-base --mapq {parameters.min_mapping_quality} --by windows.bed depth alignment.bam
gzip -dc depth.regions.bed.gz | awk {shlex.quote(MEAN_DEPTH)} > metrics.json
version=$(mosdepth --version)
printf '{{"mosdepth": "%s"}}\\n' "${{version#mosdepth }}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
