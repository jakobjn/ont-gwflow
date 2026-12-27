import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_integrated_callset import IntegratedCallset

from .inputs import Data
from .parameters import ExomiserParameters
from .resources import Resources

RETAINED = {"summary": "exomiser.json", "lines": "exomiser.jsonl.gz", "versions": "versions.json"}
JAVA, JAR = "/opt/conda/envs/exomiser/bin/java", "/opt/exomiser/exomiser-cli-15.1.0.jar"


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


def _program(step, **options):
    """Run a step of the program of this package. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant or a symptom, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = ANNOTATION_PROGRAM + files(__package__).joinpath("judge.py").read_text()
    command = shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps({"step": step} | options)])
    return f"""{command} > {step}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {step}.log >&2
    else
        echo "A file could not be read. The messages are in {step}.log in the work directory of this job." >&2
    fi
    exit 1
}}
"""


def _exomiser(resources):
    """The symptoms are only in analysis.yml, because other users can read the arguments of a process."""
    return f"""{JAVA} -Xmx{resources.heap} -XX:ActiveProcessorCount={resources.cores} -Dexomiser.data-directory="$PWD/data" -Dexomiser.hg38.data-version="$(cat genome.release)" \\
        -Dexomiser.phenotype.data-version="$(cat phenotype.release)" -jar {JAR} analyse --analysis analysis.yml"""


@task_template
def exomiser(*, callset: IntegratedCallset, referral: object, data: Data, parameters: ExomiserParameters, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Retain the place of each variant of one sample in the list of Exomiser, which knows the symptoms of the patient.

    `referral` is a JSON file with the list `hpo_terms`. It is an input and no parameter, because other users can read a command.
    """
    for record, kind in ((callset, IntegratedCallset), (data, Data), (parameters, ExomiserParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if not referral:
        raise ValueError("Provide the file with the referral of the sample")
    staged = {"integrated.vcf.gz": callset.vcf, "referral.json": referral, "genome.zip": data.genome, "phenotype.zip": data.phenotype}
    task = Task(inputs=[*staged.values()])
    target = task.target("judge", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], **asdict(resources), image=_image(image))
    # Without a symptom, the first step writes no analysis, and the last one gives this reason for every variant.
    script = f"""umask o=
trap 'rm -rf data' EXIT
{JAVA} -Xmx256m -jar {JAR} --version > version.txt
{_program('prepare', parameters=asdict(parameters))}if [ -e analysis.yml ]; then
    micromamba run -p /opt/conda/envs/runtime tabix --preset vcf given.vcf.gz 2> index.log || {{
        echo "The variants could not be indexed. The reason is in index.log in the work directory of this job." >&2
        exit 1
    }}
    {_exomiser(resources)} > exomiser.log 2>&1 || {{
        echo "Exomiser failed. Its messages are in exomiser.log in the work directory of this job." >&2
        exit 1
    }}
fi
{_program('collect')}"""
    target << shlex.join(["bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
