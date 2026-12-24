import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import Pangenome
from .resources import Resources

# The length that the Locityper documentation recommends. Locityper reads it from the counts, also when it genotypes.
KMER_LENGTH = 25
# The commands that print the version of a tool.
VERSIONS = {
    "jellyfish": "jellyfish --version | sed 's/^jellyfish //'",
    "locityper": "locityper --version | sed -n '1s/^locityper v//p'",
    "tabix": "tabix --version | sed -n '1s/.* //p'",
}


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


def _task(name, script, *args, tools, inputs, output, resources, image):
    """Run a script of this package, and retain its output and the versions of its tools. `inputs` has the names in the script."""
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    task = Task(inputs=[*inputs.values()])
    target = task.target(name, inputs=task.inputs, stage_as=inputs, outputs=[output, "versions.json"], cores=resources.cores,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    versions = [f"{tool}=$({VERSIONS[tool]})" for tool in tools]
    form = ", ".join(f'"{tool}": "%s"' for tool in tools)
    values = " ".join(f'"${tool}"' for tool in tools)
    # gwflow tracks only the command, so it holds the text of the script.
    text = "\n".join([files(__package__).joinpath(script).read_text(), *versions, f"printf '{{{form}}}\\n' {values} > versions.json"])
    target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", text,
                          name, *map(str, args)])
    task.retain("versions", source=target.output("versions.json"), path="versions.json")
    return task, target


@task_template
def kmer_counts(
    *,
    fasta: object,
    resources: Resources = Resources(8, "40g", "04:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the k-mers that a genome has more than once. Locityper needs them for its database and for every sample."""
    task, target = _task("count", "count.sh", resources.cores, KMER_LENGTH, tools=["jellyfish"], inputs={"genome.fa": fasta},
                         output="counts.jf", resources=resources, image=image)
    task.retain("counts", source=target.output("counts.jf"), path="counts.jf")
    return task


@task_template
def locus_database(
    *,
    pangenome: Pangenome,
    loci: object,
    resources: Resources = Resources(8, "32g", "24:00:00"),
    image: str | Path | None = None,
) -> Task:
    """Retain the haplotypes of every sample of a pangenome at the loci of a BED file, as the database of Locityper."""
    if not isinstance(pangenome, Pangenome):
        raise TypeError("Expected Pangenome")
    task, target = _task("database", "database.sh", resources.cores, tools=["locityper", "tabix"],
                         inputs={"pangenome.vcf.gz": pangenome.vcf, "genome.fa": pangenome.fasta, "genome.fa.fai": pangenome.fai,
                                 "counts.jf": pangenome.counts, "loci.bed": loci},
                         output="database.tar", resources=resources, image=image)
    task.retain("database", source=target.output("database.tar"), path="database.tar")
    return task
