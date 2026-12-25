import unittest

from gwflow_ont_call_qc import CountParameters, Resources, SampleCalls, count_calls

CALLS = {name: f"/results/{name}" for name in SampleCalls.__dataclass_fields__}


def build(calls=CALLS, quality=20, needed=1000, **options):
    return count_calls(**{"calls": SampleCalls(**calls), "karyotype": "/results/karyotype.json", "fai": "/bundle/genome.fa.fai", "par_regions": "/bundle/par.bed",
                          "parameters": CountParameters(quality, needed), "image": "/local/example.sif"} | options)


class CountTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: build(CALLS | {"sv_vcf": None}), lambda: build(quality=0), lambda: build(needed=True), lambda: build(needed=0.5),
            lambda: build(karyotype=None), lambda: build(fai=None), lambda: build(image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(parameters={"min_callable_genotype_quality": 20})

    def test_results(self):
        self.assertEqual(set(build().retained), {"metrics", "versions"})

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["count"].spec

        self.assertNotEqual(command(), command(quality=21))
        self.assertNotEqual(command(), command(needed=999))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
