import json
import shlex
from collections.abc import Sequence
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import Callset
from gwflow_ont_scores import GENOMES, genome_limitations

from .inputs import GenomeReference, PreparedCallset, Scored
from .parameters import SizeLimit
from .resources import Resources

ROLES = {"truth": ("PASS", "."), "calls": ("PASS",)}  # The FILTER values of the variants.
PREPARED = {"vcf": "small.vcf.gz", "tbi": "small.vcf.gz.tbi", "counts": "counts.json", "versions": "versions.json"}
SCORES = {"scores": "scores.json", "counts": "counts.csv", "annotated_vcf": "annotated.vcf.gz", "annotated_tbi": "annotated.vcf.gz.tbi",
          "versions": "versions.json"}
ERRORS = {"errors": "errors.tsv.gz"}

# hap.py runs from an environment of its own, because it needs Python 2. The other tools are in the runtime environment.
RUNTIME = "micromamba run -p /opt/conda/envs/runtime"
# hap.py reads a stratum from a plain file, and a fourth column would split it into more strata.
# It names the chromosomes itself only from the truth, so it would ignore every call on a chromosome where the truth has no variant.
INPUTS = """export HOME="$PWD" RTG_MEM={gigabytes}g
zcat --force regions | cut -f 1-3 > regions.bed
: > strata.tsv
for stratum in {strata}; do
    zcat --force "strata/$stratum" | sed '/^#/d' | cut -f 1-3 > "$stratum.bed"
    printf '%s\\t%s\\n' "$stratum" "$stratum.bed" >> strata.tsv
done
# GRCh38 has a few open bases, such as a B. They are N in the prepared callsets too, because the scorers lose variants with another one.
sed '/^>/!s/[RYSWKMBDHV]/N/Ig' genome.fa > known.fa
cp genome.fa.fai known.fa.fai"""
HAPPY = """rtg format --output genome.sdf known.fa
hap.py truth.vcf.gz calls.vcf.gz --reference known.fa --false-positives regions.bed --stratification strata.tsv \\
    --location "$(cut -f 1 regions.bed | sort -u | paste -sd ,)" --pass-only --gender none --threads {cores} \\
    --engine vcfeval --engine-vcfeval-path "$(command -v rtg)" --engine-vcfeval-template genome.sdf --report-prefix report"""
# vcfdist has no strata. Its documentation names qfy.py, which is a part of hap.py, for that.
# The low threshold makes vcfdist swap the haplotypes of a group whenever that fits better, because most phases are arbitrary.
VCFDIST = """mkdir vcfdist
{runtime} vcfdist calls.vcf.gz truth.vcf.gz known.fa --bed regions.bed --filter PASS --largest-variant {largest} \\
    --max-threads {cores} --max-ram {gigabytes} --prefix vcfdist/
{runtime} bcftools view --no-version --output-type z --write-index=tbi --output compared.vcf.gz vcfdist/summary.vcf
qfy.py compared.vcf.gz --type ga4gh --reference known.fa --false-positives regions.bed --stratification strata.tsv --write-vcf \\
    --threads {cores} --report-prefix report"""
# Neither hap.py nor its package name a version on the command line, so it comes from the record of the package.
VERSIONS = """version() { sed -n 's/^ *"version": "\\(.*\\)".*/\\1/p' /opt/conda/envs/"$1"/conda-meta/"$2"-[0-9]*.json; }
printf '{"hap.py": "%s", "rtg-tools": "%s", "vcfdist": "%s"}\\n' "$(version happy hap.py)" "$(version happy rtg-tools)" "$(version runtime vcfdist)" \\
    > versions.json"""

ARBITRARY_PHASE = ("Variants without a phase got an arbitrary one. The errors that this can cause are the phase-dependent ones, so recall and precision "
                   "are at least as high as stated.")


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


def _command(script, environment="runtime"):
    """Run a whole Bash script in an environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", f"/opt/conda/envs/{environment}", "bash", "-euo", "pipefail", "-c", f"umask o=\n{script}"])


def _python(name, *arguments):
    """The command that runs a Python file of this package, which the image does not have."""
    return shlex.join(["python", "-Ic", files(__package__).joinpath(name).read_text(), *map(str, arguments)])


@task_template
def prepared_callset(
    *,
    callset: Callset,
    role: str,
    reference: GenomeReference,
    parameters: SizeLimit,
    filters: Sequence[str] | None = None,
    resources: Resources = Resources(cores=1, memory="2g", walltime="02:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the small variants of a truth set or a callset in a form that both scorers read in the same way.

    Only records whose FILTER has no other value than `filters` are variants. The default is PASS, and also a dot for the truth.
    """
    if role not in ROLES:
        raise ValueError(f"role must be one of {', '.join(ROLES)}")
    if filters is None:
        filters = ROLES[role]
    if isinstance(filters, str) or not filters:
        raise ValueError("filters must be a list of FILTER values")
    if not isinstance(callset, Callset) or not isinstance(reference, GenomeReference):
        raise TypeError("Expected Callset and GenomeReference")
    if not isinstance(parameters, SizeLimit) or not isinstance(resources, Resources):
        raise TypeError("Expected SizeLimit and Resources")
    staged = {"input.vcf.gz": callset.vcf, "input.vcf.gz.tbi": callset.tbi, "genome.fa.fai": reference.fai}
    task = Task(inputs=[*staged.values()])
    prepare = task.target("prepare", inputs=task.inputs, stage_as=staged, outputs=[*PREPARED.values()],
                          cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    prepare << _command(f"""bcftools view input.vcf.gz \\
    | {_python("prepare.py", role, parameters.min_sv_length, "genome.fa.fai", *filters)} \\
    | bcftools view --no-version --output-type z --write-index=tbi --output small.vcf.gz -
printf '{{"bcftools": "%s"}}\\n' "$(bcftools --version | sed -n '1s/.* //p')" > versions.json""")
    for name, path in PREPARED.items():
        task.retain(name, source=prepare.output(path), path=path)
    return task


@task_template
def happy_scores(
    *,
    scored: Scored,
    reference: GenomeReference,
    parameters: SizeLimit,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain how well the variants and their genotypes match the truth, in each stratum, from hap.py with the vcfeval engine."""
    return _score(scored, reference, parameters, resources, image, compare=HAPPY, scorer="hap.py with vcfeval", unit="variants")


@task_template
def vcfdist_scores(
    *,
    scored: Scored,
    reference: GenomeReference,
    parameters: SizeLimit,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain how well the two haplotypes match the truth, in each stratum, from vcfdist."""
    return _score(scored, reference, parameters, resources, image, compare=VCFDIST, scorer="vcfdist", unit="alleles", uses_phase=True)


def _score(scored, reference, parameters, resources, image, *, compare, scorer, unit, uses_phase=False):
    if not isinstance(scored, Scored) or not isinstance(reference, GenomeReference):
        raise TypeError("Expected Scored and GenomeReference")
    if not isinstance(parameters, SizeLimit) or not isinstance(resources, Resources):
        raise TypeError("Expected SizeLimit and Resources")
    truth, limit = scored.truth, parameters.min_sv_length
    staged = {"genome.fa": reference.fasta, "genome.fa.fai": reference.fai, "regions": truth.regions}
    for side, callset in (("truth", scored.prepared_truth), ("calls", scored.calls)):
        staged |= {f"{side}.vcf.gz": callset.vcf, f"{side}.vcf.gz.tbi": callset.tbi, f"{side}.counts.json": callset.counts}
    staged |= {f"strata/{name}": path for name, path in scored.strata.items()}
    document = {
        "schema_version": 1, "genome": truth.genome, "purpose": GENOMES[truth.genome], "callset": scored.callset, "truth": truth.version,
        "scorer": scorer, "unit": unit, "min_sv_length": limit,
        "limitations": [
            *genome_limitations(truth.genome),
            f"Variants whose length changes by {limit} bases or more are left out, so a small call that describes a part of one counts as false.",
            "Nothing outside the confident regions of the truth is judged, and those leave out much of the genome that is hard to call.",
            *([ARBITRARY_PHASE] if uses_phase else []),
        ],
    }

    outputs = SCORES if uses_phase else SCORES | ERRORS
    task = Task(inputs=[*staged.values()])
    score = task.target("score", inputs=task.inputs, stage_as=staged, outputs=[*outputs.values()],
                        cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=_image(image))
    values = {"cores": resources.cores, "gigabytes": resources.scorer_gigabytes, "strata": " ".join(scored.strata), "runtime": RUNTIME, "largest": limit - 1}
    score << _command("\n".join([
        INPUTS.format(**values), compare.format(**values),
        f"{RUNTIME} {_python('scores.py', json.dumps(document), json.dumps([*scored.strata]), 'report.extended.csv', 'report.vcf.gz')}",
        "mv report.extended.csv counts.csv", "mv report.vcf.gz annotated.vcf.gz", "mv report.vcf.gz.tbi annotated.vcf.gz.tbi", VERSIONS]), "happy")
    for name, path in outputs.items():
        task.retain(name, source=score.output(path), path=path)
    return task
