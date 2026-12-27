import json
import shlex
from collections.abc import Mapping, Sequence
from dataclasses import asdict, fields
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM, AnnotationFiles
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_integrated_callset import WHY_CHECK
from gwflow_ont_ranked_candidates import INFO, RULES

from .inputs import TOOLS, Annotations, Database, GeneKnowledge
from .parameters import RankingParameters
from .resources import Resources

RETAINED = {"candidates": "candidates.jsonl", "ranking": "ranking.json", "variants": "annotated.vcf.gz", "variants_tbi": "annotated.vcf.gz.tbi", "versions": "versions.json"}
KNOWLEDGE = {"hpo_terms": "hp.obo", "hpo_genes": "phenotype_to_genes.txt", "gene_names": "gene_names.txt", "gene_panels": "gene_panels.tsv"}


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


def _command(options):
    """Run the program in the environment of the image. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant or a term of the referral, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = ANNOTATION_PROGRAM + files(__package__).joinpath("rank.py").read_text()
    script = f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(options))} > rank.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 rank.log >&2
    else
        echo "A file could not be read. The messages are in rank.log in the work directory of this job." >&2
    fi
    exit 1
}}
tabix --preset vcf annotated.vcf.gz 2> index.log || {{
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}}"""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def candidate_ranking(
    *,
    annotations: Annotations,
    referral: object,
    knowledge: GeneKnowledge,
    databases: Sequence[Database],
    parameters: RankingParameters,
    family: FamilyResult | None = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the ranked candidates of one sample, with the reasons for each place, and every other call with the reason why it is none.

    `referral` is a JSON file with `hpo_terms` and `gene_panel`. It is an input and no parameter, because other users can read a command.
    `family` is what the parents say about the sample, for the proband of a family.
    """
    for record, kind in ((annotations, Annotations), (knowledge, GeneKnowledge), (parameters, RankingParameters), (resources, Resources), *((database, Database) for database in databases)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if family is not None and not isinstance(family, FamilyResult):
        raise TypeError("Expected FamilyResult")
    if not referral:
        raise ValueError("Provide the file with the referral of the sample")
    callset = annotations.callset
    staged = {"integrated.vcf.gz": callset.vcf, "findings.json": callset.findings, "genes.tsv": callset.genes, "referral.json": referral}
    staged |= {KNOWLEDGE[field.name]: getattr(knowledge, field.name) for field in fields(knowledge) if getattr(knowledge, field.name)}
    if family:
        staged |= {"family.json": family.family} | ({"origins.vcf.gz": family.origins} if family.origins else {})
    why_not = {}
    for name in TOOLS:
        given = annotations.tools[name]
        why_not[name] = given if isinstance(given, str) else None
        if isinstance(given, AnnotationFiles):
            staged |= {f"annotations/{name}.json": given.summary, f"annotations/{name}.jsonl.gz": given.lines}
    task = Task(inputs=[*staged.values()])
    target = task.target("rank", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], cores=1, memory=resources.memory, walltime=resources.walltime,
                         image=_image(image))
    target << _command({
        "sample": callset.key.partition(".")[0], "tools": why_not, "family": family is not None, "files": [name for name in KNOWLEDGE if getattr(knowledge, name)],
        "databases": [asdict(database) | {"used": database.version is not None} for database in databases], "info": INFO, "rules": RULES, "why_check": WHY_CHECK,
        **{name: dict(value) if isinstance(value, Mapping) else value for name, value in ((field.name, getattr(parameters, field.name)) for field in fields(parameters))}})
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
