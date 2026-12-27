import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_samples import AlignedSample

from .inputs import SEX_CHROMOSOMES, CallingReference
from .parameters import DeepVariantParameters
from .resources import Resources
from .shards import divide

# The retained files by output name. Each pair is the files of a `Callset`.
CALLS = {"vcf": "calls.vcf.gz", "tbi": "calls.vcf.gz.tbi", "gvcf": "calls.g.vcf.gz", "gvcf_tbi": "calls.g.vcf.gz.tbi"}
MAX_GATHER_CORES = 4

SEX_CHROMOSOMES_OF_THE_SAMPLE = """import json, sys
karyotype = json.load(open("karyotype.json"))
if karyotype["schema_version"] != 1:
    sys.exit("karyotype.json has a schema version that this Task does not know")
print(karyotype["sex_chromosomes"])"""

# Print the header of the first file, and the records of all. DeepVariant writes the same header for every shard of a sample.
JOIN = r"""/^#/ {
    header = header $0 "\n"
    if (/^#CHROM\t/) {
        if (!first) printf "%s", first = header
        else if (header != first) { print "The shards have different headers" > "/dev/stderr"; exit 1 }
        header = ""
    }
    next
}
{ print }"""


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
    """Run a whole Bash script, and stop at the first failure. The image sets the PATH, and has no environment to start.

    The home directory is the user's own, whose Python packages would replace those of the image. So the job gets another one.
    """
    start = "umask o=\nmkdir scratch\nexport HOME=$PWD/scratch TMPDIR=$PWD/scratch"
    return shlex.join(["bash", "-euo", "pipefail", "-c", f"{start}\n{script}\nrm -r scratch"])


def _choose_ploidy(contigs):
    """Bash that puts the options for haploid calling into `ploidy`, which stays empty unless the sample has one chrX and one chrY."""
    present = [name for name in SEX_CHROMOSOMES if name in contigs]
    if not present:
        return "ploidy=()"
    return f"""for contig in {' '.join(present)}; do
    if ! grep -q "^$contig"$'\\t' par.bed; then
        echo "par.bed has no region on $contig" >&2
        exit 1
    fi
done
sex_chromosomes=$(python3 -Ic {shlex.quote(SEX_CHROMOSOMES_OF_THE_SAMPLE)})
ploidy=()
if [ "$sex_chromosomes" = XY ]; then
    ploidy=(--haploid_contigs {','.join(present)} --par_regions_bed par.bed)
fi"""


def _call(sample, contigs, model, cores):
    """Call the contigs of one shard.

    DeepVariant fails if it cannot read what the index lists. But it succeeds if the index was made from an alignment that is cut off.
    It prints its options, which tell who has one chrX and one chrY. The job log is open to other users, so the messages go to a file.
    """
    return f"""if ! samtools quickcheck alignment.bam; then
    echo "alignment.bam is damaged or cut off" >&2
    exit 1
fi
{_choose_ploidy(contigs)}
if ! /opt/deepvariant/bin/run_deepvariant --model_type {model} --ref genome.fa --reads alignment.bam \\
    --regions "{' '.join(contigs)}" --sample_name {shlex.quote(sample)} "${{ploidy[@]}}" --phase_vcf=false \\
    --output_vcf {CALLS['vcf']} --output_gvcf {CALLS['gvcf']} \\
    --num_shards {cores} --intermediate_results_dir scratch > deepvariant.log 2>&1; then
    echo "DeepVariant failed. Its messages show the sex chromosomes, so they are in deepvariant.log in the work directory of this job." >&2
    exit 1
fi"""


def _gather(shards, contigs, cores):
    """Put the calls of the shards one after the other, in the order of the reference."""
    joined = "\n".join(
        f"""for shard in {' '.join(shards)}; do bgzip --decompress --stdout "$shard.{suffix}"; done |
    awk {shlex.quote(JOIN)} | bgzip --threads {cores} > calls.{suffix}
tabix --preset vcf calls.{suffix} 2> index.log || {{
    echo "The result could not be indexed. The reason is in index.log in the work directory of this job." >&2
    exit 1
}}""" for suffix in ("vcf.gz", "g.vcf.gz"))
    # The gVCF file has records for every contig, also without reads.
    return f"""{joined}
if [ "$(tabix --list-chroms {CALLS['gvcf']} | paste -sd ' ')" != "{' '.join(contigs)}" ]; then
    echo "{CALLS['gvcf']} does not have each contig once, in the order of the reference" >&2
    exit 1
fi
deepvariant=$(/opt/deepvariant/bin/run_deepvariant --version | sed -n 's/^DeepVariant version //p')
htslib=$(tabix --version | sed -n '1s/.* //p')
printf '{{"deepvariant": "%s", "htslib": "%s"}}\\n' "${{deepvariant:?}}" "${{htslib:?}}" > versions.json"""


@task_template
def deepvariant(
    *,
    alignment: AlignedSample,
    reference: CallingReference,
    karyotype: object,
    parameters: DeepVariantParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the small variants of a sample as VCF and as gVCF, each with its index.

    `karyotype` is a karyotype document. The jobs that call chrX or chrY read it. They call them as haploid, apart from the
    pseudoautosomal regions, if the sample has one of each.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(reference, CallingReference):
        raise TypeError("Expected AlignedSample and CallingReference")
    if not isinstance(parameters, DeepVariantParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected DeepVariantParameters and Resources")
    if not karyotype:
        raise ValueError("Provide the karyotype document of the sample")
    sample = alignment.key.partition(".")[0]  # The rest names the arm.
    staged = {"alignment.bam": alignment.bam, "alignment.bam.bai": alignment.bai, "genome.fa": reference.fasta, "genome.fa.fai": reference.fai}
    ploidy = {"karyotype.json": karyotype, "par.bed": reference.par_regions} if reference.par_regions else {}
    task = Task(inputs=[*staged.values(), *ploidy.values()])
    image = _image(image)

    shards = {contigs[0] if len(contigs) == 1 else f"{contigs[0]}_to_{contigs[-1]}": contigs
              for contigs in divide(reference.called, parameters.shards)}
    calls = {}
    for name, contigs in shards.items():
        needed = staged | (ploidy if set(contigs) & set(SEX_CHROMOSOMES) else {})
        call = task.target(name, inputs=[*needed.values()], stage_as=needed, outputs=[CALLS["vcf"], CALLS["gvcf"]],
                           cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=image)
        call << _command(_call(sample, contigs, parameters.model, resources.cores))
        calls |= {f"{name}.vcf.gz": call.output(CALLS["vcf"]), f"{name}.g.vcf.gz": call.output(CALLS["gvcf"])}

    cores = min(resources.cores, MAX_GATHER_CORES)
    gather = task.target("gather", inputs=[*calls.values()], stage_as=calls, outputs=[*CALLS.values(), "versions.json"],
                         cores=cores, memory=resources.gather_memory, walltime=resources.gather_walltime, image=image)
    gather << _command(_gather(shards, reference.called, cores))
    for name, path in (CALLS | {"versions": "versions.json"}).items():
        task.retain(name, source=gather.output(path), path=path)
    return task
