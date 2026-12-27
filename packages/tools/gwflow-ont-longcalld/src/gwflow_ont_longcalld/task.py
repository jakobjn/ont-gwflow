import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import Reference
from .parameters import CallParameters
from .resources import Resources

CALLSETS = "small", "sv", "mosaic"
# Each callset is a compressed VCF and its index, as in a `Callset`.
RETAINED = {f"{callset}_{kind}": f"{callset}.vcf.gz{suffix}" for callset in CALLSETS for kind, suffix in (("vcf", ""), ("tbi", ".tbi"))} | {
    "versions": "versions.json"}
# From the release of longcallD whose version is in the path.
MOBILE_ELEMENTS = "/opt/longcallD-0.0.12/anno/AluY_L1_SVA_cons_noPA.fa"
# Write each record of longcallD to exactly one callset.
# longcallD marks a mosaic call only with a flag in INFO, and gives it PASS and a genotype, like a germline call. So its FILTER is changed.
# longcallD's own limit for SVTYPE can be lower than ours, so it is removed from the small variants.
SPLIT = r"""BEGIN { FS = OFS = "\t" }
/^##/ { print > "small.vcf"; print > "sv.vcf"; print > "mosaic.vcf"; next }
/^#CHROM/ {
    if (NF != 10 || $10 != sample) { print "The read groups of the alignment do not name the sample " sample > "/dev/stderr"; exit 1 }
    complete = 1
    print > "small.vcf"; print > "sv.vcf"
    print "##FILTER=<ID=MOSAIC,Description=\"Low-fraction mosaic call, never a germline call\">" > "mosaic.vcf"; print > "mosaic.vcf"
    next
}
$8 ~ /(^|;)SOMATIC(;|$)/ { $7 = "MOSAIC"; print > "mosaic.vcf"; next }
{
    longest = 0
    count = split($5, alleles, ",")
    for (i = 1; i <= count; i++) {
        change = length(alleles[i]) - length($4)
        if (change < 0) change = -change
        if (change > longest) longest = change
    }
    if (longest >= min_sv_length) { print > "sv.vcf"; next }
    gsub(/;SV(TYPE|LEN)=[^;]*/, "", $8)
    print > "small.vcf"
}
END { if (!complete) exit 1 }"""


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


@task_template
def longcalld_call(
    *,
    alignment: AlignedSample,
    reference: Reference,
    parameters: CallParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the small variants, the structural variants, and the mosaic calls of a sample as three callsets.

    The alignment must name the sample in SM of its read groups, as the first part of its key does.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(reference, Reference):
        raise TypeError("Expected AlignedSample and Reference")
    if not isinstance(parameters, CallParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected CallParameters and Resources")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai}
    task = Task(inputs=[*staged.values()])
    target = task.target(
        "call",
        inputs=task.inputs,
        stage_as=staged,
        outputs=[*RETAINED.values()],
        cores=resources.cores,
        memory=resources.memory,
        walltime=resources.walltime,
        image=_image(image),
    )
    sample = alignment.key.partition(".")[0]
    # longcallD succeeds even if it cannot read all of the alignment. Only messages of HTSlib show that.
    # Its messages count the variants of each chromosome, which shows the sex, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
if ! longcallD call --ont --autosome-XY --threads {resources.cores} --min-mapq {parameters.min_mapping_quality} \\
    --min-bq {parameters.min_base_quality} --min-cov {parameters.min_depth} --alt-cov {parameters.min_alt_reads} \\
    --alt-ratio {parameters.min_alt_fraction} --min-sv-len {parameters.caller_min_sv_length} --mosaic \\
    --som-alt {parameters.min_mosaic_reads} --som-mei-alt {parameters.min_mosaic_mei_reads} \\
    --max-somvar {parameters.max_mosaic_in_window},{parameters.mosaic_window} --trans-elem {MOBILE_ELEMENTS} \\
    --out-vcf all.vcf genome.fa alignment.bam 2> longcalld.log || grep -q -e '^\\[E::' -e 'EOF marker is absent' longcalld.log
then
    echo "longcallD failed, or could not read the whole alignment. Its messages can show the sex, so they are in longcalld.log in" \\
        "the work directory of this job." >&2
    exit 1
fi
awk -v sample={shlex.quote(sample)} -v min_sv_length={parameters.min_sv_length} {shlex.quote(SPLIT)} all.vcf
for callset in {" ".join(CALLSETS)}; do
    bcftools sort --temp-dir sorting --output-type z --write-index=tbi --output "$callset.vcf.gz" "$callset.vcf" 2> sort.log || {{
        echo "The calls of longcallD could not be sorted. The reason is in sort.log in the work directory of this job." >&2
        exit 1
    }}
done
longcalld=$(longcallD call --version)
bcftools=$(bcftools --version-only | sed 's/+.*//')
printf '{{"longcallD": "%s", "bcftools": "%s"}}\\n' "${{longcalld:?}}" "${{bcftools:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
