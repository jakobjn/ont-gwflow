import json
import shlex
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_integrated_callset import IntegratedCallset

from .inputs import Annotations
from .parameters import AnnotsvParameters
from .resources import Resources

RETAINED = {"summary": "annotsv.json", "lines": "annotsv.jsonl.gz", "versions": "versions.json"}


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


def _program(step):
    """Run a step of the program of this package. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = ANNOTATION_PROGRAM + files(__package__).joinpath("judge.py").read_text()
    return f"""{_in('runtime')} python -Ic {shlex.quote(program)} {shlex.quote(json.dumps({'step': step}))} > {step}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {step}.log >&2
    else
        echo "A file could not be read. The messages are in {step}.log in the work directory of this job." >&2
    fi
    exit 1
}}
"""


def _in(environment):
    return f"micromamba run -p /opt/conda/envs/{environment}"


def _annotsv(parameters):
    """AnnotSV writes into its directory of annotations, so every job has its own copy, and removes it. Without the option -hpo, AnnotSV uses no network, and it is not given here."""
    arguments = ["AnnotSV", "-annotationsDir", "annotations", "-SVinputFile", "given.bed", "-SVinputInfo", "1", "-svtBEDcol", "4", "-genomeBuild", "GRCh38", "-tx", parameters.genes, "-annotationMode", "full",
                 "-benignAF", f"{parameters.benign_share:.10g}", "-SVminSize", "50", "-overlap", "100", "-reciprocal", "0", "-rankFiltering", "1-5,NA", "-vcf", "0", "-outputDir", "judged", "-outputFile", "result.tsv"]
    return f"""trap 'rm -rf annotations' EXIT
mkdir annotations
tar --extract --gzip --file annotations.tar.gz --directory annotations 2> unpack.log || {{
    echo "The archive with the annotations cannot be unpacked. The messages are in unpack.log in the work directory of this job." >&2
    exit 1
}}
{_in('annotsv')} {shlex.join(arguments)} > annotsv.log 2>&1 || {{
    echo "AnnotSV failed. Its messages are in annotsv.log in the work directory of this job." >&2
    exit 1
}}
"""


@task_template
def annotsv(*, callset: IntegratedCallset, annotations: Annotations, parameters: AnnotsvParameters, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Retain the class that AnnotSV gives to each deletion and duplication of one sample. It says about every other record why AnnotSV did not get it."""
    for record, kind in ((callset, IntegratedCallset), (annotations, Annotations), (parameters, AnnotsvParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    staged = {"integrated.vcf.gz": callset.vcf, "annotations.tar.gz": annotations.archive}
    task = Task(inputs=[*staged.values()])
    target = task.target("judge", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], cores=1, **asdict(resources), image=_image(image))
    target << shlex.join(["bash", "-euo", "pipefail", "-c", f"umask o=\n{_program('prepare')}{_annotsv(parameters)}{_program('collect')}"])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
