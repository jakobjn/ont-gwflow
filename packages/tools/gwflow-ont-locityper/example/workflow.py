import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_locityper import GenotypeParameters, Panel, Pangenome, Resources, kmer_counts, locus_database, locus_genotypes, panel_loci
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()
count = gwf.task(kmer_counts(fasta="genome.fa", resources=Resources(**profile["count"]), image=image),
                 alias="count", key="example", result_dir="count")
database = gwf.task(
    locus_database(pangenome=Pangenome("pangenome.vcf.gz", "genome.fa", "genome.fa.fai", count.outputs["counts"]), loci="loci.bed",
                   resources=Resources(**profile["database"]), image=image),
    alias="database", key="example", result_dir="database",
)
gwf.task(
    locus_genotypes(sample=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"), karyotype="karyotype.json",
                    panel=Panel("genome.fa", "genome.fa.fai", count.outputs["counts"], database.outputs["database"]), loci=panel_loci("loci.bed"),
                    parameters=GenotypeParameters(**profile["parameters"]), resources=Resources(**profile["genotype"]), image=image),
    alias="genotype", key="S1.A3", result_dir="S1/A3/locityper",
)
