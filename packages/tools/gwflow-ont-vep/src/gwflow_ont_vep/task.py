import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_annotation_result import ANNOTATION_PROGRAM
from gwflow_ont_integrated_callset import IntegratedCallset

from .inputs import Genome
from .parameters import VepParameters
from .resources import Resources

FIELDS = ["Consequence", "SYMBOL", "Gene", "Feature", "EXON", "INTRON", "HGVSc", "HGVSp", "HGVS_OFFSET", "Protein_position", "MANE", "CANONICAL"]
RUNS = "callset", "more"  # The second one has the places of a record besides its own
RETAINED = {"summary": "vep.json", "lines": "vep.jsonl.gz", "versions": "versions.json"}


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


def _command(environment, script):
    return shlex.join(["micromamba", "run", "-p", f"/opt/conda/envs/{environment}", "bash", "-euo", "pipefail", "-c", f"umask o=\n{script}"])


def _program(name, options):
    """Run a program of this package. Its text is in the command, because gwflow tracks only that.

    A message can hold a variant, and the job log is open to other users. So the messages stay in the work directory, and only a reason that names nothing goes to the log.
    """
    program = ANNOTATION_PROGRAM + "".join(files(__package__).joinpath(f"{part}.py").read_text() for part in ("common", name))
    return f"""python -Ic {shlex.quote(program)} {shlex.quote(json.dumps(options))} > {name}.log 2>&1 || {{
    if [ $? = 3 ]; then
        tail -n 1 {name}.log >&2
    else
        echo "A file could not be read. The messages are in {name}.log in the work directory of this job." >&2
    fi
    exit 1
}}
"""


# VEP needs a sorted file with an index, and warns about each feature that it does not know. The README says why the names of the contigs change.
REFERENCE = r"""bgzip --decompress --stdout published.gff3.gz | awk -F '\t' '$3 == "transcript" && !seen[$1]++ {print $1}' > contigs.txt
missing=$(awk 'NR == FNR {genome[$1]; next} !($1 in genome)' genome.fa.fai contigs.txt)
[ -z "$missing" ] || { echo "The genes are on contigs that the genome does not have:" $missing >&2; exit 1; }
names='s/^chrM\t/MT\t/; s/^chr//'
sed "$names" genome.fa.fai > genome.ensembl.fai
bgzip --decompress --stdout published.gff3.gz | awk -F '\t' '$3 ~ /^(gene|transcript|exon|CDS)$/' | sed "$names" | LC_ALL=C sort -t $'\t' -k1,1 -k4,4n -k5,5n -S 500M | bgzip > genes.gff3.gz
tabix --preset gff genes.gff3.gz
"""


def _vep(name, distance, cores):
    arguments = ["vep", "--species", "homo_sapiens", "--assembly", "GRCh38", "--gff", "genes.gff3.gz", "--fasta", "genome.fa", "--input_file", f"{name}.vcf.gz", "--format", "vcf",
                 "--output_file", f"{name}.annotated.vcf.gz", "--vcf", "--compress_output", "bgzip", "--no_stats", "--hgvs", "--hgvsp_use_prediction", "--numbers", "--symbol", "--mane", "--canonical",
                 "--distance", str(distance), "--max_sv_size", "-1", "--dont_skip", "--fields", ",".join(FIELDS), *(["--fork", str(cores)] if cores > 1 else [])]
    # Without a cache and a database, VEP turns the network off itself and says so. Its own option for that asks for a cache.
    return f"""{shlex.join(arguments)} > {name}.log 2>&1 || {{
    echo "VEP failed. Its messages are in {name}.log in the work directory of this job." >&2
    exit 1
}}
grep -q "Setting offline mode" {name}.log || {{
    echo "VEP did not say that it works offline" >&2
    exit 1
}}
"""


@task_template
def vep(*, callset: IntegratedCallset, genome: Genome, parameters: VepParameters, resources: Resources = Resources(), image: str | Path | None = None) -> Task:
    """Retain the effect of each variant of one sample in each transcript of GENCODE, with its HGVS names. It runs offline, and says about which records VEP has no answer."""
    for record, kind in ((callset, IntegratedCallset), (genome, Genome), (parameters, VepParameters), (resources, Resources)):
        if not isinstance(record, kind):
            raise TypeError(f"Expected {kind.__name__}")
    image = _image(image)
    small = {"cores": 1, "memory": resources.small_memory, "walltime": resources.small_walltime, "image": image}
    task = Task(inputs=[callset.vcf, genome.fasta, genome.fai, genome.genes_gff3])

    genes, given, annotated = ["genes.gff3.gz", "genes.gff3.gz.tbi"], [f"{name}.vcf.gz" for name in RUNS], [f"{name}.annotated.vcf.gz" for name in RUNS]
    prepare = task.target("prepare", inputs=[callset.vcf, genome.fai, genome.genes_gff3], outputs=[*given, *genes, "genome.ensembl.fai", "contigs.txt"], **small,
                          stage_as={"integrated.vcf.gz": callset.vcf, "genome.fa.fai": genome.fai, "published.gff3.gz": genome.genes_gff3})
    prepare << _command("runtime", REFERENCE + _program("prepare", {}))

    staged = {name: prepare.output(name) for name in given + genes} | {"genome.fa": genome.fasta, "genome.fa.fai": prepare.output("genome.ensembl.fai")}
    annotate = task.target("annotate", inputs=[*staged.values()], stage_as=staged, outputs=annotated, cores=resources.cores, memory=resources.memory, walltime=resources.walltime, image=image)
    # With a fixed order in the hashes of Perl, the same input gives the same result.
    annotate << _command("vep", "export PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0\n" + "".join(_vep(name, parameters.distance, resources.cores) for name in RUNS))

    staged = {name: annotate.output(name) for name in annotated} | {"contigs.txt": prepare.output("contigs.txt"), "integrated.vcf.gz": callset.vcf}
    collect = task.target("collect", inputs=[*staged.values()], stage_as=staged, outputs=[*RETAINED.values()], **small)
    collect << _command("runtime", _program("collect", {"fields": FIELDS}))
    for name, path in RETAINED.items():
        task.retain(name, source=collect.output(path), path=path)
    return task
