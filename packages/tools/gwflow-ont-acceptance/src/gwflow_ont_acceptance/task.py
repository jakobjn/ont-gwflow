import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_scores import GENOMES

from .inputs import Evidence, Release
from .parameters import Criteria
from .resources import Resources

PYTHON = ("micromamba", "run", "-p", "/opt/conda/envs/runtime", "python")
VERSIONS = shlex.join([*PYTHON, "-Ic", "import json, platform, scipy; print(json.dumps({'python': platform.python_version(), 'scipy': scipy.__version__}))"])
OUTPUTS = {"evaluation": "evaluation.json", "report": "evaluation.html", "versions": "versions.json"}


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
def acceptance_evaluation(
    *,
    release: Release,
    criteria: Criteria,
    evidence: Evidence,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain for every class of variants whether the evidence supports the claim of the laboratory. It accepts nothing. A person does that."""
    if not isinstance(release, Release) or not isinstance(criteria, Criteria) or not isinstance(evidence, Evidence) or not isinstance(resources, Resources):
        raise TypeError("Expected Release, Criteria, Evidence, and Resources")
    if evidence.document["manifest_sha256"] != release.manifest_sha256:
        raise ValueError(f"The evidence is from the release with the checksum {evidence.document['manifest_sha256']}, but this one has {release.manifest_sha256}")
    if criteria.document["fixed_on"] > evidence.document["first_result_on"]:
        raise ValueError(f"The criteria were fixed on {criteria.document['fixed_on']}, after the first result of {evidence.document['first_result_on']}. "
                         "Whoever knows a result can choose a target that it meets.")
    if unknown := {entry["class"] for entry in evidence.document["confirmed"]} - set(criteria.keys):
        raise ValueError(f"The criteria have no class {', '.join(sorted(unknown))}")
    staged = {f"{name}/{number}.json": path for name, paths in (("scores", evidence.files), ("campaigns", evidence.campaigns)) for number, path in enumerate(paths)}
    task = Task(inputs=[*dict.fromkeys(staged.values())])
    target = task.target("evaluation", inputs=task.inputs, stage_as=staged, outputs=[*OUTPUTS.values()],
                         cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    request = {"release": dict(release.names), "manifest_sha256": release.manifest_sha256, "basecall_models": list(release.basecall_models),
               "science_profile_sha256": release.science_profile_sha256, "benchmark_version": release.benchmark_version,
               "genomes": GENOMES, "criteria": dict(criteria.document), "evidence": dict(evidence.document)}
    # Sorted, because attaching an acceptance record can change the order of the names in the manifest, and that is no other release.
    program = files(__package__).joinpath("evaluate.py").read_text()
    target << f"umask o=\n{shlex.join([*PYTHON, '-Ic', program, json.dumps(request, sort_keys=True)])}\n{VERSIONS} > versions.json"
    for name, path in OUTPUTS.items():
        task.retain(name, source=target.output(path), path=path)
    return task
