import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import AlignedSample

from .inputs import ImprintedRegions, Reference, methylation_loci
from .parameters import ModkitParameters
from .resources import Resources

RETAINED = {"result": "result.json", "methylation": "methylation.tsv", "versions": "versions.json"}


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
def modkit(
    *,
    alignment: AlignedSample,
    karyotype: object,
    reference: Reference,
    regions: ImprintedRegions,
    parameters: ModkitParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the methylation of each imprinted region, for each haplotype. The license of modkit allows research only.

    The reads of `alignment` have the tags MM and ML, and HP and PS where their haplotype is known. `karyotype` is the document of the sample.
    """
    for value, kind in ((alignment, AlignedSample), (reference, Reference), (regions, ImprintedRegions), (parameters, ModkitParameters), (resources, Resources)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if not karyotype:
        raise ValueError("Provide the karyotype of the sample")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai, "karyotype.json": karyotype}
    # The command holds the regions, so the file is an input only for the check that it exists.
    task = Task(inputs=[*staged.values(), regions.path])
    target = task.target("measure", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=resources.cores, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": alignment.key.partition(".")[0], "cores": resources.cores, "regions": regions.version,
                                    "loci": [locus.record() for locus in methylation_loci(regions, parameters.min_studies)]}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("measure.py").read_text()
    # Methylation can show a disease. So other users get no access to the files, and the messages do not go to the job log, which is open to them.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > modkit.log 2>&1; then
    echo "The measurement of the methylation failed. Its messages can hold findings, so they are in modkit.log in the work directory of this job." >&2
    exit 1
fi
modkit=$(modkit --version | sed 's/.* //')
printf '{{"modkit": "%s"}}\\n' "${{modkit:?}}" > versions.json"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
