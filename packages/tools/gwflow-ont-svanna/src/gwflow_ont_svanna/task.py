import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_integrated_callset import IntegratedCallset

from .inputs import Database, Ontology
from .parameters import SvannaParameters
from .resources import Resources, SimilarityResources

TABLE = "term-pair-similarity.csv.gz"
RETAINED = {"summary": "svanna.json", "lines": "svanna.jsonl.gz", "versions": "versions.json"}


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


def _source(*names):
    return "".join(files(__package__).joinpath(f"{name}.py").read_text() for name in names)


def _python(program, *arguments):
    """The text of a program is in the command, because gwflow tracks only that."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, *arguments])


def _svanna(heap, *arguments):
    # `svanna-cli` has no option for the memory, so this starts its file as it does.
    return f"""micromamba run -p /opt/conda/envs/svanna bash -c 'exec java -Xmx{heap} -jar "$CONDA_PREFIX/share/svanna-1.2.1-0/svanna-cli.jar" "$@"' svanna-cli {shlex.join(arguments)}"""


def _ontology(ontology):
    """The published files under the names that SvAnna expects."""
    return {"hp.json": ontology.terms, "phenotype.hpoa": ontology.diseases, "mim2gene_medgen": ontology.disease_genes, "hgnc_complete_set.txt": ontology.gene_names}


@task_template
def term_similarity(*, ontology: Ontology, resources: SimilarityResources = SimilarityResources(), image: str | Path | None = None) -> Task:
    """Retain the table that says how much each two terms of HPO have in common. It depends on no sample, so make it once for each release of the ontology."""
    if not isinstance(ontology, Ontology) or not isinstance(resources, SimilarityResources):
        raise TypeError("Expected an Ontology and SimilarityResources")
    staged = _ontology(ontology)
    versions = json.dumps({"svanna": "1.2.1"}, indent=2)
    task = Task(inputs=[*staged.values()])
    target = task.target("table", inputs=[*staged.values()], stage_as=staged, outputs=[TABLE, "versions.json"], cores=1, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    # SvAnna downloads each of the four files that is not there. All of them are, so it uses no network.
    script = f"""mkdir -p data/phenotype
for name in {shlex.join(staged)}; do ln -s "../../$name" "data/phenotype/$name"; done
{_svanna(resources.heap, 'setup-phenotype', '--data-directory', 'data')} >&2
{_python(_source('releases', 'table'))}
mv data/phenotype/{TABLE} {TABLE}
printf '%s\\n' {shlex.quote(versions)} > versions.json
"""
    target << shlex.join(["bash", "-euo", "pipefail", "-c", script])
    task.retain("table", source=target.output(TABLE), path=TABLE)
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task


def _program(step, **options):
    """Run a step of the program of this package. A message can hold a variant or a symptom, and the job log is open to other users.

    So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    return f"""{_python(ANNOTATION_PROGRAM + _source('releases', 'judge'), json.dumps({'step': step} | options))} > {step}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {step}.log >&2
    else
        echo "A file could not be read. The messages are in {step}.log in the work directory of this job." >&2
    fi
    exit 1
}}
"""


@task_template
def svanna(*, callset: IntegratedCallset, referral: object, database: Database, parameters: SvannaParameters, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Retain the place of each structural variant of one sample in the list of SvAnna, which knows the symptoms of the patient.

    `referral` is a JSON file with the list `hpo_terms`. It is an input and no parameter, because other users can read a command.
    """
    for record, kind in ((callset, IntegratedCallset), (database, Database), (parameters, SvannaParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if not referral:
        raise ValueError("Provide the file with the referral of the sample")
    staged = {"integrated.vcf.gz": callset.vcf, "referral.json": referral, "svanna.zip": database.archive, TABLE: database.similarity} | _ontology(database.ontology)
    task = Task(inputs=[*staged.values()])
    target = task.target("judge", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    prioritize = _svanna(resources.heap, "prioritize", "--data-directory", "data", "--phenopacket", "phenopacket.json", "--vcf", "given.vcf", "--out-dir", "judged", "--prefix", "result", "--output-format", "tsv",
                         "--uncompressed-output", "--n-threads", str(resources.cores), "--frequency-threshold", f"{100 * parameters.frequent_share:.10g}", "--overlap-threshold", f"{100 * parameters.min_overlap:.10g}")
    script = f"""umask o=
trap 'rm -rf data' EXIT
{_svanna('256m', '--version')} > version.txt
{_program('prepare')}if [ -e given.vcf ]; then
    {prioritize} > svanna.log 2>&1 || {{
        echo "SvAnna failed. Its messages are in svanna.log in the work directory of this job." >&2
        exit 1
    }}
fi
{_program('collect', frequent_share=parameters.frequent_share)}"""
    target << shlex.join(["bash", "-euo", "pipefail", "-c", script])
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
