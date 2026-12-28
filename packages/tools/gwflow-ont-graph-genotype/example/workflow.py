import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_graph_genotype import (
    GenotypeParameters, GenotypeReference, GenotypeResources, OpenCalls, PangenomeIndex, SplitResources, WindowParameters, WindowResources,
    choose_windows, graph_genotypes, split_graph,
)
from gwflow_ont_samples import AlignedSample, Callset

directory = Path(__file__).parent
profile = tomllib.loads((directory / "profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
reference = GenotypeReference.from_index("genome.fa", directory / "genome.fa.fai", "par.bed")
gwf = Workflow()
# The reference pipeline normally supplies these parts.
parts = gwf.task(
    split_graph(gbz="graph.gbz", fai="genome.fa.fai", resources=SplitResources(memory="500m", walltime="00:10:00"), image=image),
    alias="vg_split", key="example", result_dir="reference/parts",
)
windows = gwf.task(
    choose_windows(
        calls=OpenCalls(Callset("S1.A3", "calls.vcf.gz", "calls.vcf.gz.tbi"), "unresolved.bed.gz"),
        reference=reference,
        parameters=WindowParameters(**profile["windows"]),
        resources=WindowResources(**profile["resources"]["windows"]),
        image=image,
    ),
    alias="windows", key="S1.A3", result_dir="S1/A3/windows",
)
gwf.task(
    graph_genotypes(
        windows=windows.outputs["windows"],
        callset="calls.vcf.gz",
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        reference=reference,
        graph=PangenomeIndex("graph.gbz", "graph.dist", "graph.longread.withzip.min", "graph.longread.zipcodes",
                             {name: parts.outputs[name] for name in reference.chromosomes}),
        parameters=GenotypeParameters(**profile["genotypes"]),
        resources=GenotypeResources(**profile["resources"]["genotypes"]),
        image=image,
    ),
    alias="graph", key="S1.A3", result_dir="S1/A3/graph",
)
