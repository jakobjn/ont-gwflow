import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import Reference
from .parameters import CallParameters
from .resources import Resources

RETAINED = {"vcf": "sv.vcf.gz", "tbi": "sv.vcf.gz.tbi", "snf": "sv.snf", "versions": "versions.json"}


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
def sniffles2_call(
    *,
    alignment: AlignedSample,
    reference: Reference,
    parameters: CallParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the structural variants of a sample as a compressed VCF with its index, and Sniffles2's own file for calling several samples together."""
    if not isinstance(alignment, AlignedSample) or not isinstance(reference, Reference):
        raise TypeError("Expected AlignedSample and Reference")
    if not isinstance(parameters, CallParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected CallParameters and Resources")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta,
              "genome.fa.fai": reference.fai, "repeats.bed": reference.tandem_repeats}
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
    # Sniffles2 succeeds even if one of its processes fails, and then leaves out the variants of a chromosome. Only its messages show that.
    # They also count variants, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
contigs=$(cut -f 1 genome.fa.fai | grep -xE 'chr([1-9]|1[0-9]|2[0-2]|X|Y)' | sed 's/^/--contig=/') || {{
    echo "The reference has none of chr1 to chr22, chrX, and chrY" >&2
    exit 1
}}
if ! sniffles --input alignment.bam --reference genome.fa --tandem-repeats repeats.bed --sample-id {shlex.quote(sample)} $contigs \\
    --minsupport {parameters.min_support} --mapq {parameters.min_mapping_quality} --minsvlen {parameters.min_sv_length} \\
    --threads {resources.cores} --vcf calls.vcf --snf {RETAINED['snf']} > sniffles2.log 2>&1 ||
    grep -q -e '^\\[E::' -e ' ERROR ' sniffles2.log
then
    echo "Sniffles2 failed, or could not read the whole alignment. Its messages are in sniffles2.log in the work directory of this job." >&2
    exit 1
fi
# Without the date, the same calls always give the same file.
sed '/^##fileDate=/d' calls.vcf | bgzip > {RETAINED['vcf']}
tabix --preset vcf {RETAINED['vcf']}
printf '{{"sniffles2": "%s"}}\\n' "$(sniffles --version | sed 's/.* //')" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
