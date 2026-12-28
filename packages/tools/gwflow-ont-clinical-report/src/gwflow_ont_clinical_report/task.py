import json
import re
import shlex
from collections.abc import Collection, Mapping
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_review_record import DECISIONS_PROGRAM, REVIEW_VERSION

from .inputs import Alignment, Genome, SignedReview
from .parameters import ReportParameters, ReviewParameters
from .resources import Resources

PARENTS = "mother", "father"
# The results that both documents read. A review has more of them, and the reviewers sign for all.
NEEDED = ("align/verdict", "haplotag/bam", "haplotag/bai", "integration/findings", "integration/genes", "integration/unanswered", "annotation/candidates", "annotation/ranking", "annotation/variants",
          "annotation/variants_tbi")
REPORTED = "integration/findings", "annotation/candidates", "annotation/variants", "annotation/variants_tbi"
CHECKSUMS = """import hashlib, json, sys
found = {}
for name in json.loads(sys.argv[1]):
    with open(f"results/{name}", "rb") as stream:
        found[name] = hashlib.file_digest(stream, "sha256").hexdigest()
with open("checksums.json", "w") as output:
    json.dump(found, output, indent=2)
"""
BUNDLE = ("review.html", "candidates.tsv", "session.xml", "reads.bam", "reads.bam.bai", "calls.vcf.gz", "calls.vcf.gz.tbi", "genes.gff3", "reference.fa.gz", "reference.fa.gz.fai",
          "reference.fa.gz.gzi", "facts.json", "unsigned.json", "versions.json")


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
    """Run a program in the environment of the image. Its text is in the command, because gwflow tracks only that.

    A message can hold a name or a variant, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log. The first line
    keeps other users out of all new files.
    """
    return f"""umask o=
{shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, json.dumps(request)])} > messages.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 messages.log >&2
    else
        echo "A file could not be read or written. The messages are in messages.log in the work directory of this job." >&2
    fi
    exit 1
}}"""


def _program(*names):
    return "\n\n".join([ANNOTATION_PROGRAM, *(files(__package__).joinpath(f"{name}.py").read_text() for name in names)])


def _staged(results):
    """The path of each result in the work directory. The names go into a command and into messages."""
    if not all(re.fullmatch("[a-z0-9_]+/[a-z0-9_]+", name) for name in results):
        raise ValueError("Name each result by its stage and output, as in align/verdict")
    return {f"results/{name}": source for name, source in results.items()}


@task_template
def review_bundle(
    *,
    sample: str,
    runs: Mapping[str, str],
    results: Mapping[str, object],
    verdicts: Collection[str],
    referral: object,
    genome: Genome,
    parameters: ReviewParameters,
    parents: Mapping[str, Alignment] | None = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain what two people need to review a sample, as one directory that still works after somebody copied it, and a review record that lacks only what they add.

    `runs` has the identity of each sequencing run. `results` has every result that the reviewers sign for, by names such as align/verdict, and at least those in NEEDED. A family result has the names
    family/family, family/new_variants, and family/joint_calls. `verdicts` has the names of those that are verdicts. `referral` is a JSON file with `hpo_terms`, `gene_panel`, `specimen_type`, and
    `consent`. It is an input and no parameter, because other users can read a command. `parents` has the reads of the mother and of the father, if the page may show them.
    """
    if not isinstance(parameters, ReviewParameters) or not isinstance(resources, Resources) or not isinstance(genome, Genome):
        raise TypeError("Expected ReviewParameters, Resources, and Genome")
    if missing := [name for name in NEEDED if name not in results]:
        raise ValueError(f"The review needs these results too: {', '.join(missing)}")
    if not verdicts or not set(verdicts) <= results.keys():
        raise ValueError("Name the verdict of each gate among the results")
    if not referral:
        raise ValueError("Provide the file with the referral of the sample")
    parents = parents or {}
    if not set(parents) <= set(PARENTS) or not all(isinstance(alignment, Alignment) for alignment in parents.values()):
        raise ValueError("Provide the Alignment of the mother, of the father, or of both")
    staged = _staged(results)
    task = Task(inputs=[*results.values(), referral, *vars(genome).values(), *(path for alignment in parents.values() for path in vars(alignment).values())])
    shared = {"cores": 1, "memory": resources.memory, "walltime": resources.walltime, "image": _image(image)}
    # The checksum of an alignment takes longer than everything else. So a page that fails does not need it again.
    checksums = task.target("checksums", inputs=[*results.values()], stage_as=staged, outputs=["checksums.json"], **shared)
    checksums << _command(CHECKSUMS, sorted(results))
    alignments = {"reads": Alignment(results["haplotag/bam"], results["haplotag/bai"]), **parents}
    more = {"checksums.json": checksums.output("checksums.json"), "referral.json": referral, "reference.fa": genome.fasta, "reference.fa.fai": genome.fai, "genes.gff3.gz": genome.genes}
    for name, alignment in alignments.items():
        more |= {f"{name}_all.bam": alignment.bam, f"{name}_all.bam.bai": alignment.bai}
    read = {name: source for name, source in results.items() if not name.startswith("haplotag/") or name.endswith("versions")}
    outputs = [*BUNDLE, *(f"{parent}.bam{suffix}" for parent in parents for suffix in ("", ".bai"))]
    target = task.target("bundle", inputs=[*read.values(), *more.values()], stage_as=_staged(read) | more, outputs=outputs, **shared)
    marks = parameters.acceptance and {"classes": [{name: entry[name] for name in ("title", "claimable")} for entry in parameters.acceptance.classes]}
    target << _command(_program("document", "wording", "facts", "evidence", "bundle"), {
        "review_version": REVIEW_VERSION, "sample": sample, "runs": dict(runs), "results": sorted(read), "verdicts": [*verdicts], "parents": [parent for parent in PARENTS if parent in parents], **asdict(parameters), "acceptance": marks})
    for name in outputs:
        task.retain(name.removesuffix(".json").removesuffix(".html").replace(".", "_"), source=target.output(name), path=name)
    return task


@task_template
def clinical_report(
    *,
    review: SignedReview,
    unsigned: object,
    facts: object,
    results: Mapping[str, object],
    verdicts: Collection[str],
    parameters: ReportParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the report on a sample as one HTML file, which needs no other file and no network.

    `unsigned` and `facts` are from the current review bundle, and `results` are those of the bundle. The job fails if the record was signed for other results, if a verdict says stop, or if an entry of
    the record differs from what the results say.
    """
    if not isinstance(review, SignedReview) or not isinstance(parameters, ReportParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected SignedReview, ReportParameters, and Resources")
    if not verdicts:
        raise ValueError("Provide the verdict of each gate")
    if missing := [name for name in (*REPORTED, *verdicts) if name not in results]:
        raise ValueError(f"The report needs these results too: {', '.join(missing)}")
    read = {name: results[name] for name in (*REPORTED, *verdicts)}
    staged = {"unsigned.json": unsigned, "facts.json": facts} | _staged(read)
    task = Task(inputs=[unsigned, facts, *read.values()])
    signed = task.logical_input("review", identity=review.identity, files={"record": review.path}, metadata={})
    target = task.target(
        "report",
        inputs=[unsigned, facts, *read.values(), signed],
        stage_as=staged,
        outputs=["report.html", "versions.json"],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    target << _command(DECISIONS_PROGRAM + _program("document", "wording", "facts", "report"), {"results": sorted(read), "verdicts": [*verdicts], **asdict(parameters)})
    task.retain("report", source=target.output("report.html"), path="report.html")
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task
