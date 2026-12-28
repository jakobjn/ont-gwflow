import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_backbone import BackboneCalls, BackboneParameters, Callsets, PangenomeIndex, Reference, backbone
from gwflow_ont_graph_genotype import SplitResources, split_graph
from gwflow_ont_samples import AlignedSample, Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
index = Path(__file__).with_name("genome.fa.fai").read_text().splitlines()
contigs = {name: int(length) for name, length, *_ in map(str.split, index)}
images = json.loads(os.environ.get("WORKFLOW_IMAGES", "{}"))
gwf = Workflow()
# The reference pipeline normally supplies these parts.
parts = gwf.task(
    split_graph(gbz="graph.gbz", fai="genome.fa.fai", resources=SplitResources(memory="1g", walltime="00:10:00"), image=images.get("graph")),
    alias="vg_split", key="example", result_dir="reference/parts",
)
gwf.task(
    backbone(
        sample="S1",
        calls=BackboneCalls(
            callsets=Callsets(raw_calls="raw_calls.tsv", **{name: Callset("S1.A3", f"{name}.vcf.gz", f"{name}.vcf.gz.tbi")
                                                           for name in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus")}),
            cnvs="cnvs.json",
        ),
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        reference=Reference("genome.fa", "genome.fa.fai", tandem_repeats="repeats.bed", par_regions="par.bed"),
        contigs=contigs,
        graph=PangenomeIndex("graph.gbz", "graph.dist", "graph.longread.withzip.min", "graph.longread.zipcodes",
                             {name: parts.outputs[name] for name in contigs if name in parts.outputs}),
        parameters=BackboneParameters.from_profile(profile["parameters"]),
        resources=profile["resources"],
        images=images,
    ),
    alias="backbone",
    key="S1.A3",
    result_dir="S1/A3/backbone",
)
