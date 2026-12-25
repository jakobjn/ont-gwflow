import unittest

from gwflow_ont_samples import Callset
from gwflow_ont_spectre import BinDepths, Resources, SpectreParameters, spectre_calls

DEPTHS = BinDepths("/depth/depth.regions.bed.gz", "/depth/depth.mosdepth.summary.txt")
VARIANTS = Callset("S1.A3", "/deepvariant/calls.vcf.gz", "/deepvariant/calls.vcf.gz.tbi")


def build(bin_size=1000, min_length=100_000, fasta="/bundle/genome.fa", resources=Resources(), image="/local/example.sif", variants=VARIANTS):
    return spectre_calls(depths=DEPTHS, small_variants=variants, fasta=fasta, fai="/bundle/genome.fa.fai",
                         parameters=SpectreParameters(bin_size, min_length), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(bin_size=0), lambda: build(min_length=1e5), lambda: build(min_length=True), lambda: build(fasta=None),
                              lambda: BinDepths("depth.regions.bed.gz", None), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(variants="/deepvariant/calls.vcf.gz")

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "depth/depth.regions.bed.gz": DEPTHS.bed, "depth/depth.mosdepth.summary.txt": DEPTHS.summary, "genome.fa": "/bundle/genome.fa",
            "genome.fa.fai": "/bundle/genome.fa.fai", "small_variants.vcf.gz": VARIANTS.vcf, "small_variants.vcf.gz.tbi": VARIANTS.tbi})
        self.assertEqual(set(task.retained), {"calls", "vcf", "bed", "versions"})

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        self.assertNotEqual(command(), command(min_length=200_000))
        self.assertNotEqual(command(), command(bin_size=500))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
