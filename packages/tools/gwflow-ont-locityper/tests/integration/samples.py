"""Build a panel, and genotype each sample in samples.json with it."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_locityper import GenotypeParameters, Panel, Pangenome, Resources, kmer_counts, locus_database, locus_genotypes, panel_loci
from gwflow_ont_samples import AlignedSample

request = json.loads(Path("samples.json").read_text())
options = {"resources": Resources(1, "1g", "00:10:00"), "image": os.environ["WORKFLOW_SIF"]}
gwf = Workflow()
counts = gwf.task(kmer_counts(fasta="genome.fa", **options), alias="count", key="panel", result_dir="count").outputs["counts"]
database = gwf.task(locus_database(pangenome=Pangenome("pangenome.vcf.gz", "genome.fa", "genome.fa.fai", counts), loci="loci.bed", **options),
                    alias="database", key="panel", result_dir="database").outputs["database"]
for key in request["samples"]:
    gwf.task(
        locus_genotypes(sample=AlignedSample(f"{key}.A3", f"{key}.bam", f"{key}.bam.bai"), karyotype=f"{key}.json",
                        panel=Panel("genome.fa", "genome.fa.fai", counts, database), loci=panel_loci(request["loci"]),
                        parameters=GenotypeParameters(**request["parameters"]), **options),
        alias="genotype", key=key, result_dir=key,
    )
