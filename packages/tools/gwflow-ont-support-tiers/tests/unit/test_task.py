import unittest

from gwflow_ont_samples import Callset
from gwflow_ont_support_tiers import MergedCalls, Resources, TierParameters, support_tiers

PARAMETERS = {"deepvariant_error_mode": "pileup", "min_depth_overlap": 0.5, "min_depth_visible_length": 100000}


def callset(name, key="S1.A3"):
    return Callset(key, f"/merge/{name}.vcf.gz", f"/merge/{name}.vcf.gz.tbi")


def build(mosaic=callset("mosaic"), cnvs="/cnv/cnvs.json", resources=Resources(), image="/local/example.sif", **changed):
    return support_tiers(calls=MergedCalls(callset("merged"), mosaic, cnvs), parameters=TierParameters(**PARAMETERS | changed), resources=resources, image=image)


class TierTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(mosaic=callset("mosaic", "S2.A3")), lambda: build(cnvs=None), lambda: build(deepvariant_error_mode="read_signatures"),
                              lambda: build(min_depth_overlap=0), lambda: build(min_depth_overlap=50), lambda: build(min_depth_visible_length=0.5),
                              lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build(resources={"memory": "1g"}), lambda: build(mosaic="/merge/mosaic.vcf.gz")):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_staged_inputs_and_results(self):
        self.assertEqual(build().targets["judge"].stage_as, {
            "merged.vcf.gz": "/merge/merged.vcf.gz", "mosaic.vcf.gz": "/merge/mosaic.vcf.gz", "cnvs.json": "/cnv/cnvs.json"})
        self.assertEqual(set(build().retained), {"vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "unresolved", "unresolved_tbi", "versions"})

    def test_every_parameter_changes_the_command(self):
        def command(**options):
            return build(**options).targets["judge"].spec

        changed = {"deepvariant_error_mode": "phased_consensus", "min_depth_overlap": 0.6, "min_depth_visible_length": 50000}
        self.assertEqual(changed.keys(), PARAMETERS.keys())
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changed.items())}), len(PARAMETERS) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))
