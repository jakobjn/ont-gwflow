import unittest
from dataclasses import asdict

from gwflow_ont_backbone import BackboneCalls, BackboneParameters, Callsets, MergeParameters, Reference, TierParameters, backbone
from gwflow_ont_samples import Callset

CHILDREN = "merge", "tiers"
RESOURCES = {"merge": {"cores": 2, "memory": "8g", "walltime": "01:00:00"}, "tiers": {"memory": "2g", "walltime": "01:00:00"}}
IMAGES = {child: f"/local/{child}.sif" for child in CHILDREN}
PARAMETERS = BackboneParameters(merge=MergeParameters("deepvariant", "deepvariant", 50, 10000, 500, 0.8), tiers=TierParameters("pileup", 0.5, 100000))
CALLSETS = Callsets(raw_calls="/sv/raw_calls.tsv", **{name: Callset("S1.A3", f"/calls/{name}.vcf.gz", f"/calls/{name}.vcf.gz.tbi")
                                                     for name in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus")})
CALLS = BackboneCalls(CALLSETS, "/cnv/cnvs.json")


def build(calls=CALLS, parameters=PARAMETERS, resources=RESOURCES, images=IMAGES):
    return backbone(calls=calls, karyotype="/align/karyotype.json", reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/trf.bed", "/bundle/par.bed"),
                    parameters=parameters, resources=resources, images=images)


class BackboneTests(unittest.TestCase):
    def test_validate_before_submission(self):
        with self.assertRaisesRegex(ValueError, "Provide resources for exactly merge, tiers, not merge"):
            build(resources={"merge": RESOURCES["merge"]})
        with self.assertRaisesRegex(ValueError, "There are images for aardvark, but the children are merge, tiers"):
            build(images=IMAGES | {"aardvark": "/local/aardvark.sif"})
        with self.assertRaises(ValueError):
            BackboneCalls(CALLSETS, None)
        for build_invalid in (lambda: build(calls=CALLSETS), lambda: build(parameters={}), lambda: BackboneCalls("/calls", "/cnv/cnvs.json"),
                              lambda: BackboneParameters(PARAMETERS.tiers, PARAMETERS.merge), lambda: build(resources=RESOURCES | {"tiers": {"cores": 4}})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_the_parameters_come_from_one_table_of_a_science_profile(self):
        table = {name: asdict(getattr(PARAMETERS, name)) for name in CHILDREN}
        self.assertEqual(BackboneParameters.from_profile(table), PARAMETERS)
        for wrong in ({**table, "resolve": {}}, {"merge": table["merge"]}, {**table, "tiers": table["tiers"] | {"depth": 30}}):
            with self.subTest(names=[*wrong]), self.assertRaises(TypeError):
                BackboneParameters.from_profile(wrong)

    def test_every_file_of_every_child_is_retained(self):
        self.assertEqual(set(build().retained), {
            *(f"merge_{name}" for name in ("vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "calls", "versions")),
            *(f"tiers_{name}" for name in ("vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "unresolved", "unresolved_tbi", "versions"))})
