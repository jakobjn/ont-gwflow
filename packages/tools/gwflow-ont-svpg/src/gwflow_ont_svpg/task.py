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

# Compare the length of each chromosome in the reference with that of its segments in the graph. `names` has the chromosomes.
COMPARE_LENGTHS = r"""BEGIN { FS = "\t"; split(names, chromosomes, " ") }
FILENAME == "genome.fa.fai" { bases[$1] = $2; next }
$1 == "S" && /\tSR:i:0(\t|$)/ {
    for (tag = 4; tag <= NF; tag++) if (sub(/^SN:Z:(.*[#|])?/, "", $tag)) contig = $tag
    found[contig] += length($3)
}
END {
    for (i = 1; i in chromosomes; i++) {
        name = chromosomes[i]
        if (found[name] != bases[name]) {
            printf "%s has %d bases in the reference, and %d in the graph\n", name, bases[name], found[name] > "/dev/stderr"
            wrong = 1
        }
    }
    exit wrong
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


@task_template
def svpg_call(
    *,
    alignment: AlignedSample,
    reference: Reference,
    parameters: CallParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the structural variants of a sample as a compressed VCF with its index.

    SVPG compares the reads with the reference, and with a graph that has the variants of many people.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(reference, Reference):
        raise TypeError("Expected AlignedSample and Reference")
    if not isinstance(parameters, CallParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected CallParameters and Resources")
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta,
              "genome.fa.fai": reference.fai, "graph": reference.graph}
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
    program = files(__package__).joinpath("run_svpg.py").read_text()
    # The messages count the variants, so they stay in the work directory, closed to other users.
    target << _command(f"""umask o=
contigs=$(cut -f 1 genome.fa.fai | grep -xE 'chr([1-9]|1[0-9]|2[0-2]|X|Y)' | paste -sd ' ') || {{
    echo "The reference has none of chr1 to chr22, chrX, and chrY" >&2
    exit 1
}}
gzip --decompress --stdout --force graph | tee graph.gfa | awk -v "names=$contigs" {shlex.quote(COMPARE_LENGTHS)} genome.fa.fai -
mkdir svpg sorting
if ! python -Ic {shlex.quote(program)} call --bam alignment.bam --ref genome.fa --gfa graph.gfa --read ont --num_threads {resources.cores} \\
    --min_support {parameters.min_support} --min_mapq {parameters.min_mapping_quality} \\
    --min_sv_size {parameters.min_sv_length} --max_sv_size {parameters.max_sv_length} \\
    --working_dir svpg --out calls.vcf --contigs $contigs > svpg.log 2>&1 ||
    grep -q '^\\[E::' svpg.log
then
    echo "SVPG failed, or could not read the whole alignment. Its messages are in svpg.log in the work directory of this job." >&2
    exit 1
fi
# SVPG names every sample `Sample`. Without the date, the same calls always give the same file.
awk -v sample={shlex.quote(sample)} 'BEGIN {{ FS = OFS = "\\t" }} /^##fileDate=/ {{ next }} /^#CHROM/ {{ $10 = sample }} {{ print }}' svpg/calls.vcf |
    bcftools sort --temp-dir sorting --output-type z --write-index=tbi --output {RETAINED['vcf']} 2> sort.log || {{
    echo "The calls of SVPG could not be sorted. The reason is in sort.log in the work directory of this job." >&2
    exit 1
}}
rm -r svpg graph.gfa  # They have reads and the whole graph, and can be larger than the alignment.
svpg=$(svpg --version | sed 's/.* v//')
minigraph=$(minigraph --version | sed 's/-.*//')
bcftools=$(bcftools --version-only | sed 's/+.*//')
printf '{{"SVPG": "%s", "minigraph": "%s", "bcftools": "%s"}}\\n' "${{svpg:?}}" "${{minigraph:?}}" "${{bcftools:?}}" > versions.json""")
    for name, path in RETAINED.items():
        task.retain(name, source=target.output(path), path=path)
    return task
