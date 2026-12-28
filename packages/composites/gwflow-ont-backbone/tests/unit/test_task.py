import unittest
from dataclasses import asdict

from gwflow_ont_backbone import (
    BackboneCalls, BackboneParameters, Callsets, GenotypeParameters, MergeParameters, PangenomeIndex, Reference, TierParameters, WindowParameters, backbone,
)
from gwflow_ont_samples import AlignedSample, Callset

CHILDREN = "merge", "tiers", "windows", "graph", "resolve", "verdict"
WITH_PARAMETERS = "merge", "tiers", "windows", "graph"
SMALL = {"memory": "2g", "walltime": "01:00:00"}
RESOURCES = dict.fromkeys(CHILDREN, SMALL) | {"merge": {"cores": 2, "memory": "8g", "walltime": "01:00:00"}, "graph": {"cores": 2, "map_cores": 8}}
IMAGES = {child: f"/local/{child}.sif" for child in CHILDREN}
PARAMETERS = BackboneParameters(
    merge=MergeParameters("deepvariant", "deepvariant", 50, 10000, 500, 0.8), tiers=TierParameters("pileup", 0.5, 100000, "graph_genotyping"),
    windows=WindowParameters(10000, 10000, 7), graph=GenotypeParameters(20, 10, 200, 0.95, 7))
CALLSETS = Callsets(raw_calls="/sv/raw_calls.tsv", **{name: Callset("S1.A3", f"/calls/{name}.vcf.gz", f"/calls/{name}.vcf.gz.tbi")
                                                     for name in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus")})
CALLS = BackboneCalls(CALLSETS, "/cnv/cnvs.json")
GRAPH = PangenomeIndex("/bundle/graph.gbz", "/bundle/graph.dist", "/bundle/graph.min", "/bundle/graph.zipcodes",
                       {name: f"/bundle/{name}.gbz" for name in ("chr1", "chr2", "chrX")})
CONTIGS = {"chr1": 1000, "chr2": 900, "chrX": 800, "chrM": 100}


def build(calls=CALLS, parameters=PARAMETERS, resources=RESOURCES, images=IMAGES, graph=GRAPH, alignment="S1.A3"):
    return backbone(sample="S1", calls=calls, alignment=AlignedSample(alignment, "/align/a.bam", "/align/a.bam.bai"), karyotype="/align/karyotype.json",
                    reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/trf.bed", "/bundle/par.bed"), contigs=CONTIGS, graph=graph,
                    parameters=parameters, resources=resources, images=images)


class BackboneTests(unittest.TestCase):
    def test_validate_before_submission(self):
        with self.assertRaisesRegex(ValueError, "Provide resources for exactly merge, tiers, windows, graph, resolve, verdict, not merge"):
            build(resources={"merge": RESOURCES["merge"]})
        with self.assertRaisesRegex(ValueError, "There are images for aardvark, but the children are merge, tiers, windows, graph, resolve, verdict"):
            build(images=IMAGES | {"aardvark": "/local/aardvark.sif"})
        with self.assertRaises(ValueError):
            BackboneCalls(CALLSETS, None)
        with self.assertRaisesRegex(ValueError, "The alignment is of S2.A3, and the callsets are of S1.A3"):
            build(alignment="S2.A3")
        # What counts as a run of one base is one thing, which two Tasks have to know.
        with self.assertRaisesRegex(ValueError, "min_homopolymer_length"):
            BackboneParameters(PARAMETERS.merge, PARAMETERS.tiers, WindowParameters(10000, 10000, 8), PARAMETERS.graph)
        for build_invalid in (lambda: build(calls=CALLSETS), lambda: build(parameters={}), lambda: BackboneCalls("/calls", "/cnv/cnvs.json"),
                              lambda: BackboneParameters(PARAMETERS.tiers, PARAMETERS.merge, PARAMETERS.windows, PARAMETERS.graph), lambda: build(graph="/bundle/graph.gbz"),
                              lambda: build(resources=RESOURCES | {"tiers": {"cores": 4}})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_the_parameters_come_from_one_table_of_a_science_profile(self):
        table = {name: asdict(getattr(PARAMETERS, name)) for name in WITH_PARAMETERS}
        self.assertEqual(BackboneParameters.from_profile(table), PARAMETERS)
        for wrong in ({**table, "resolve": {}}, {"merge": table["merge"]}, {**table, "tiers": table["tiers"] | {"depth": 30}}):
            with self.subTest(names=[*wrong]), self.assertRaises(TypeError):
                BackboneParameters.from_profile(wrong)

    def test_every_file_of_every_child_is_retained(self):
        self.assertEqual(set(build().retained), {
            *(f"merge_{name}" for name in ("vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "calls", "versions")),
            *(f"{child}_{name}" for child in ("tiers", "resolve")
              for name in ("vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "unresolved", "unresolved_tbi", "versions")),
            "windows", "windows_metrics", "windows_versions", "graph_answers", "graph_metrics", "graph_versions", "verdict", "verdict_versions"})
