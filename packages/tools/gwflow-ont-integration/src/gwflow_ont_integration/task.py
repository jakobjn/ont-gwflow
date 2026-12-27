import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_integrated_callset import GENE_COLUMNS, INFO, REASONS, UNANSWERED_COLUMNS
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, RESULT_PROGRAM

from .inputs import Evidence, Reference
from .parameters import IntegrationParameters
from .resources import Resources

RETAINED = {"vcf": "integrated.vcf.gz", "tbi": "integrated.vcf.gz.tbi", "findings": "findings.json", "unanswered": "unanswered.bed.gz",
            "unanswered_tbi": "unanswered.bed.gz.tbi", "callable": "callable.bed.gz", "callable_tbi": "callable.bed.gz.tbi", "genes": "genes.tsv",
            "metrics": "metrics.json", "versions": "versions.json"}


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


def _command(name, options, after=""):
    """Run a program of this package in the environment of the image. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = RESULT_PROGRAM + "".join(files(__package__).joinpath(f"{part}.py").read_text() for part in ("common", name))
    script = f"""umask o=
python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(options))} > {name}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {name}.log >&2
    else
        echo "A file could not be read. The messages are in {name}.log in the work directory of this job." >&2
    fi
    exit 1
}}
{after}"""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


@task_template
def integration(
    *,
    evidence: Evidence,
    reference: Reference,
    parameters: IntegrationParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the integrated callset of one sample: every variant with its last tier, every finding, and every place without an answer."""
    for record, kind in ((evidence, Evidence), (reference, Reference), (parameters, IntegrationParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    if unknown := {name for rule in parameters.confirm for name in rule.get("modules", ())} - evidence.modules.keys():
        raise ValueError(f"A rule of confirm names a module that does not exist: {', '.join(sorted(unknown))}")
    staged = {"phased.vcf.gz": evidence.phased.vcf, "mosaic.vcf.gz": evidence.mosaic.vcf, "cnvs.json": evidence.cnvs, "karyotype.json": evidence.karyotype,
              "blocks.bed": evidence.phase_blocks, "phase_genes.tsv": evidence.phase_genes, "genes.gff3.gz": reference.genes_gff3}
    if reference.par_regions:
        staged["par.bed"] = reference.par_regions
    staged |= {f"modules/{name}.json": result for name, result in evidence.modules.items()}
    task = Task(inputs=[evidence.gvcf, *staged.values()])
    options = {"cores": 1, "memory": resources.memory, "walltime": resources.walltime, "image": _image(image)}

    # The gVCF file has far more records than everything else together, so it is read next to the rest.
    cover = task.target("cover", inputs=[evidence.gvcf], stage_as={"calls.g.vcf.gz": evidence.gvcf}, outputs=["uncovered.tsv.gz"], **options)
    cover << _command("cover", {"min_genotype_quality": parameters.min_genotype_quality})

    staged["uncovered.tsv.gz"] = cover.output("uncovered.tsv.gz")
    target = task.target("integrate", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], **options)
    target << _command("integrate", {
        "sample": evidence.key.partition(".")[0], "modules": sorted(evidence.modules),
        "module_schema_version": MODULE_RESULT_SCHEMA["properties"]["schema_version"]["const"], "confirm": [dict(rule) for rule in parameters.confirm],
        "max_distance": parameters.max_distance, "min_calls_against": parameters.min_calls_against, "max_share_against": parameters.max_share_against,
        "info": INFO, "reasons": REASONS, "gene_columns": GENE_COLUMNS, "unanswered_columns": UNANSWERED_COLUMNS,
    }, """{ tabix --preset vcf integrated.vcf.gz && tabix --preset bed unanswered.bed.gz && tabix --preset bed callable.bed.gz; } 2> index.log || {
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
