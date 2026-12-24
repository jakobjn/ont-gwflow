import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import IdentitySites
from .parameters import IdentityParameters
from .resources import Resources

RETAINED = {"sketch": "sample.somalier", "metrics": "metrics.json", "versions": "versions.json"}
# The laboratory's name of the sample must not reach a file name, an argument, or a message. No sample key can have a hyphen.
RENAME = r"""BEGIN { FS = OFS = "\t" }
/^#CHROM/ { if (NF != 10) { print "The genotype file has " NF - 9 " samples, not 1" > "/dev/stderr"; exit 1 }; $10 = "independent-genotype" }
{ print }"""
NO_GENOTYPE = "No independent genotype was delivered for this sample."
# One row describes the pair, and its columns are found by their names.
CONCORDANCE = r"""BEGIN { FS = "\t" }
NR == 1 { sub(/^#/, ""); for (i = 1; i <= NF; i++) column[$i] = i; next }
{ pairs++; sites = $column["n"]; concordance = $column["concordance"]; relatedness = $column["relatedness"] }
END {
    if (pairs != 1) { print "somalier compared " pairs + 0 " pairs, not 1" > "/dev/stderr"; exit 1 }
    if (sites < min_sites) {
        reason = "\"Only " sites " sites could be compared, and at least " min_sites " are needed.\""; concordance = relatedness = "null"
    } else reason = "null"
    row = "{\"metric\": \"%s\", \"value\": %s, \"reason\": %s}"
    printf "{\"schema_version\": 1, \"metrics\": [\n  " row ",\n  " row ",\n  " row "\n]}\n", \
        "identity_concordance", concordance, reason, "relatedness", relatedness, reason, "identity_sites", sites, "null"
}"""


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


def _command(script):
    """Run a whole Bash script in the environment of the image, and stop at the first failure."""
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script])


def _compare(min_sites):
    """Compare the sketch with the genotype. somalier can print the sex of a sample, so its messages stay in the work directory."""
    return f"""gzip -dcf genotype.vcf | awk {shlex.quote(RENAME)} | bgzip > renamed.vcf.gz
tabix --preset vcf renamed.vcf.gz
somalier extract --sites sites.vcf.gz --fasta genome.fa --out-dir genotype renamed.vcf.gz
if ! SOMALIER_REPORT_ALL_PAIRS=1 somalier relate --sites sites.vcf.gz --output-prefix pair \\
    sample.somalier genotype/independent-genotype.somalier > relate.log 2>&1; then
    echo "somalier relate failed. Its messages can hold findings, so they are in relate.log in the work directory of this job." >&2
    exit 1
fi
awk -v min_sites={min_sites} {shlex.quote(CONCORDANCE)} pair.pairs.tsv > metrics.json"""


@task_template
def somalier_identity(
    *,
    alignment: AlignedSample,
    sites: IdentitySites,
    parameters: IdentityParameters,
    genotype: object | None = None,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a sketch of a sample's genotypes, and how well it agrees with a genotype from an independent assay.

    `genotype` is a VCF with one sample on the same reference. Without it, the identity has a reason instead of a value.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(sites, IdentitySites):
        raise TypeError("Expected AlignedSample and IdentitySites")
    if not isinstance(parameters, IdentityParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected IdentityParameters and Resources")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai,
              "sites.vcf.gz": sites.vcf, "genome.fa": sites.fasta, "genome.fa.fai": sites.fai}
    if genotype is None:
        metrics = {"schema_version": 1, "metrics": [{"metric": "identity_concordance", "value": None, "reason": NO_GENOTYPE}]}
        compare = f"echo {shlex.quote(json.dumps(metrics))} > metrics.json"
    else:
        staged["genotype.vcf"] = genotype
        compare = _compare(parameters.min_sites)
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "identity",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=1,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    # A sketch identifies a person, so other users get no access to the files. It is named after the sample in the BAM header.
    target << _command(f"""umask o=
somalier extract --sites sites.vcf.gz --fasta genome.fa --out-dir extracted alignment.bam
mv extracted/*.somalier sample.somalier
{compare}
version=$(somalier 2>&1 | sed -n 's/^somalier version: //p')
printf '{{"somalier": "%s", "htslib": "%s"}}\\n' "$version" "$(tabix --version | sed -n '1s/.* //p')" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
