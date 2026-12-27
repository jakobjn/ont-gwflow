import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_module_result import RESULT_PROGRAM
from gwflow_ont_samples import AlignedSample

from .inputs import Reference, RepeatCatalogue, repeat_loci
from .parameters import RepeatParameters
from .resources import Resources

RETAINED = {"result": "result.json", "alleles": "alleles.tsv", "longtr": "longtr.vcf.gz", "strdust": "strdust.vcf", "versions": "versions.json"}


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
def repeats(
    *,
    alignment: AlignedSample,
    karyotype: object,
    reference: Reference,
    catalogue: RepeatCatalogue,
    parameters: RepeatParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the module result with the length of each chosen repeat, and the alleles that LongTR and STRdust found.

    The reads of `alignment` have the tags HP and PS where their haplotype is known. `karyotype` is the document of the sample.
    """
    for value, kind in ((alignment, AlignedSample), (reference, Reference), (catalogue, RepeatCatalogue), (parameters, RepeatParameters), (resources, Resources)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if not karyotype:
        raise ValueError("Provide the karyotype of the sample")
    loci = repeat_loci(catalogue, parameters.loci)
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai,
              "karyotype.json": karyotype, "catalogue.json": catalogue.path}
    task = Task(inputs=[*staged.values()])
    target = task.target("measure", inputs=task.inputs, stage_as=staged, outputs=[*RETAINED.values()], cores=resources.cores, memory=resources.memory,
                         walltime=resources.walltime, image=_image(image))
    request = asdict(parameters) | {"sample": alignment.key.partition(".")[0], "loci": [locus.record() for locus in loci], "catalogue": catalogue.version,
                                    "cores": resources.cores}
    # gwflow tracks only the command, so it holds the text of the program.
    program = RESULT_PROGRAM + files(__package__).joinpath("measure.py").read_text()
    # The length of a repeat is a finding. So other users get no access to the files, and the messages do not go to the job log, which is open to them.
    # The program of LongTR states a wrong version, so its version comes from the package.
    script = f"""umask o=
if ! python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(request))} > repeats.log 2>&1; then
    echo "The measurement of the repeats failed. Its messages can hold findings, so they are in repeats.log in the work directory of this job." >&2
    exit 1
fi
longtr=$(echo /opt/conda/envs/longtr/conda-meta/longtr-*.json | sed 's/.*longtr-\\([^-]*\\)-.*/\\1/')
strdust=$(STRdust --version | sed 's/.* //')
printf '{{"longtr": "%s", "strdust": "%s"}}\\n' "${{longtr:?}}" "${{strdust:?}}" > versions.json"""
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
