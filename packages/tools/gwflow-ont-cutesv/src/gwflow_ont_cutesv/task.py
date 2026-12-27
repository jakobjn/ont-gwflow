import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import Reference
from .parameters import CallParameters
from .resources import Resources

RETAINED = {"vcf": "sv.vcf.gz", "tbi": "sv.vcf.gz.tbi", "versions": "versions.json"}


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
def cutesv_call(
    *,
    alignment: AlignedSample,
    reference: Reference,
    parameters: CallParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the structural variants of a sample as a compressed VCF with its index."""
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
    # If the calls of a chromosome fail, cuteSV writes "LocalError" in its messages, leaves them out, and succeeds.
    # The messages also name the variants, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
if ! awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {{ print $1 "\\t0\\t" $2 }}' genome.fa.fai | grep . > called.bed; then
    echo "The reference has none of chr1 to chr22, chrX, and chrY" >&2
    exit 1
fi
mkdir signatures sorting
if ! cuteSV --genotype --sample {shlex.quote(sample)} -include_bed called.bed --threads {resources.cores} \\
    --min_support {parameters.min_support} --min_mapq {parameters.min_mapping_quality} \\
    --min_size {parameters.min_sv_length} --max_size {parameters.max_sv_length} \\
    --max_cluster_bias_INS {parameters.max_cluster_bias_ins} --diff_ratio_merging_INS {parameters.diff_ratio_merging_ins} \\
    --max_cluster_bias_DEL {parameters.max_cluster_bias_del} --diff_ratio_merging_DEL {parameters.diff_ratio_merging_del} \\
    alignment.bam genome.fa calls.vcf signatures > cutesv.log 2>&1 ||
    grep -q -e '^\\[E::' -e LocalError cutesv.log
then
    echo "cuteSV failed, or could not read the whole alignment. Its messages are in cutesv.log in the work directory of this job." >&2
    exit 1
fi
# Without the date, the same calls always give the same file.
sed '/^##fileDate=/d' calls.vcf |
    bcftools sort --temp-dir sorting --output-type z --write-index=tbi --output {RETAINED['vcf']} 2> sort.log || {{
    echo "The calls of cuteSV could not be sorted. The reason is in sort.log in the work directory of this job." >&2
    exit 1
}}
cutesv=$(cuteSV --version | sed 's/.* //')
bcftools=$(bcftools --version-only | sed 's/+.*//')
printf '{{"cuteSV": "%s", "bcftools": "%s"}}\\n' "${{cutesv:?}}" "${{bcftools:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
