import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_locityper import Pangenome, Resources, kmer_counts, locus_database

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()
count = gwf.task(kmer_counts(fasta="genome.fa", resources=Resources(**profile["count"]), image=image),
                 alias="count", key="example", result_dir="count")
gwf.task(
    locus_database(pangenome=Pangenome("pangenome.vcf.gz", "genome.fa", "genome.fa.fai", count.outputs["counts"]), loci="loci.bed",
                   resources=Resources(**profile["database"]), image=image),
    alias="database", key="example", result_dir="database",
)
