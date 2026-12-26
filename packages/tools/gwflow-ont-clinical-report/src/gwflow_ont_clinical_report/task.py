import json
import re
import shlex
from collections.abc import Collection, Mapping
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_integrated_callset import WHY_CHECK, ZYGOSITIES

from .inputs import ReviewedCallset, SignedReview
from .parameters import Release, ReportParameters
from .resources import Resources

PYTHON = ("micromamba", "run", "-p", "/opt/conda/envs/runtime", "python")
VERSIONS = shlex.join([*PYTHON, "-Ic", "import json, platform; print(json.dumps({'python': platform.python_version()}))"])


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


def _command(program, request):
    """Run a program of this package, and then record the version of Python. The text of the program is part of the command.

    The first line keeps other users out of all new files.
    """
    text = files(__package__).joinpath(program).read_text()
    return f"umask o=\n{shlex.join([*PYTHON, '-Ic', text, json.dumps(request)])}\n{VERSIONS} > versions.json"


def _staged(results):
    """The path of each result in the work directory. The names go into a command and into messages."""
    if not results or not all(re.fullmatch("[a-z0-9_]+/[a-z0-9_]+", name) for name in results):
        raise ValueError("Name each result by its stage and output, as in align/verdict")
    return {f"results/{name}": source for name, source in results.items()}


@task_template
def unsigned_review(
    *,
    sample: str,
    runs: Mapping[str, str],
    release: Release,
    results: Mapping[str, object],
    verdicts: Collection[str],
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the review record of a sample as it is before two people sign it. It has the checksum of every result that they review.

    `runs` has the identity of each sequencing run, and `results` the files, by names such as align/verdict. `verdicts` has the names of
    those that are verdicts. The record lists their checks that did not pass, so nobody has to look for them.
    """
    if not isinstance(release, Release) or not isinstance(resources, Resources):
        raise TypeError("Expected Release and Resources")
    if not verdicts or not set(verdicts) <= results.keys():
        raise ValueError("Name the verdict of each gate among the results")
    staged = _staged(results)
    task = Task(inputs=[*results.values()])
    target = task.target(
        "review",
        inputs=[*results.values()],
        stage_as=staged,
        outputs=["unsigned.json", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    target << _command("unsigned.py", {
        "sample": sample, "runs": dict(runs), "release": asdict(release), "results": sorted(results), "verdicts": sorted(verdicts)})
    task.retain("unsigned", source=target.output("unsigned.json"), path="unsigned.json")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task


@task_template
def clinical_report(
    *,
    review: SignedReview,
    unsigned: object,
    verdicts: Mapping[str, object],
    callsets: Mapping[str, ReviewedCallset],
    parameters: ReportParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the report on a sample as one HTML file, which needs no other file and no network.

    `unsigned` is the unsigned review of the current results. The job fails if the record was signed for other results, if a verdict says
    stop, or if a callset lacks a variant that the reviewers want to report.
    """
    if not isinstance(review, SignedReview) or not isinstance(parameters, ReportParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected SignedReview, ReportParameters, and Resources")
    if not all(isinstance(callset, ReviewedCallset) for callset in callsets.values()):
        raise TypeError("Expected a ReviewedCallset for each callset")
    if not verdicts:
        raise ValueError("Provide the verdict of each gate")
    results = {**verdicts, **{name: callset.vcf for name, callset in callsets.items()}}
    staged = {"unsigned.json": unsigned} | _staged(results)
    task = Task(inputs=[unsigned, *results.values()])
    signed = task.logical_input("review", identity=review.identity, files={"record": review.path}, metadata={})
    target = task.target(
        "report",
        inputs=[unsigned, *results.values(), signed],
        stage_as=staged,
        outputs=["report.html", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    target << _command("report.py", {
        "verdicts": sorted(verdicts), "callsets": {name: callsets[name].title for name in sorted(callsets)},
        "meanings": {"ZYGOSITY": ZYGOSITIES, "WHY_CHECK": WHY_CHECK}, **asdict(parameters)})
    task.retain("report", source=target.output("report.html"), path="report.html")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task
