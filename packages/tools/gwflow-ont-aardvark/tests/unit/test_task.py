import unittest

from gwflow_ont_aardvark import Callsets, MergeParameters, Reference, Resources, merge_callsets
from gwflow_ont_samples import Callset

VCFS = "deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus"
CALLSETS = {name: Callset("S1.A3", f"/calls/{name}.vcf.gz", f"/calls/{name}.vcf.gz.tbi") for name in VCFS} | {"raw_calls": "/calls/raw_calls.tsv"}
PARAMETERS = {"tandem_repeats_lead": "deepvariant", "elsewhere_lead": "deepvariant", "min_variant_gap": 50, "max_compared_length": 10000,
              "max_distance": 500, "min_sequence_similarity": 0.8}


def build(karyotype="/align/karyotype.json", par_regions="/bundle/par.bed", resources=Resources(), image="/local/example.sif", **changed):
    return merge_callsets(callsets=Callsets(**CALLSETS), reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/trf.bed", par_regions),
                          karyotype=karyotype, parameters=MergeParameters(**PARAMETERS | changed), resources=resources, image=image)


class MergeTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(karyotype=None), lambda: build(tandem_repeats_lead="sniffles2"), lambda: build(elsewhere_lead=""),
                              lambda: build(min_variant_gap=0), lambda: build(max_compared_length="10000"), lambda: build(max_distance=-1),
                              lambda: build(min_sequence_similarity=80), lambda: build(image="relative.sif"), lambda: Resources(cores=0),
                              lambda: Callsets(**CALLSETS | {"consensus": Callset("S2.A3", "/calls/a.vcf.gz", "/calls/a.vcf.gz.tbi")}),
                              lambda: Callsets(**CALLSETS | {"raw_calls": None}), lambda: Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", None)):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build(resources={"cores": 1}), lambda: Callsets(**CALLSETS | {"longcalld": None})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_staged_inputs_and_results(self):
        needed = {f"{name}.vcf.gz{suffix}": f"/calls/{name}.vcf.gz{suffix}" for name in VCFS for suffix in ("", ".tbi")} | {
            "raw_calls.tsv": "/calls/raw_calls.tsv", "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai",
            "repeats.bed": "/bundle/trf.bed", "karyotype.json": "/align/karyotype.json"}
        self.assertEqual(build().targets["merge"].stage_as, needed | {"par.bed": "/bundle/par.bed"})
        self.assertEqual(build(par_regions=None).targets["merge"].stage_as, needed)
        self.assertEqual(set(build().retained), {"vcf", "tbi", "mosaic_vcf", "mosaic_tbi", "calls", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["merge"].spec

        changed = {name: "longcalld" if isinstance(value, str) else value + 1 if isinstance(value, int) else value - 0.1 for name, value in PARAMETERS.items()}
        commands = {command(), command(resources=Resources(cores=1)), *(command(**{name: value}) for name, value in changed.items())}
        self.assertEqual(len(commands), len(PARAMETERS) + 2)
        self.assertEqual(command(), command(resources=Resources(memory="16g", walltime="24:00:00")))
