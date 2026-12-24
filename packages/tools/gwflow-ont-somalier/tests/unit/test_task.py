import unittest

from gwflow_ont_samples import AlignedSample, Genotype
from gwflow_ont_somalier import IdentityParameters, IdentitySites, Resources, somalier_identity

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
SITES = IdentitySites("/bundle/sites.vcf.gz", "/bundle/genome.fa", "/bundle/genome.fa.fai")


GENOTYPE = Genotype("/delivery/LAB-1/LAB-1.vcf", "0" * 64)


def build(genotype=GENOTYPE, min_sites=100, **options):
    return somalier_identity(alignment=ALIGNMENT, sites=SITES, genotype=genotype, parameters=IdentityParameters(min_sites),
                             **({"image": "/local/example.sif"} | options))


class IdentityTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_sites=0), lambda: build(min_sites="100"), lambda: build(min_sites=True),
                              lambda: IdentitySites("a.vcf.gz", "", "a.fa.fai"), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_a_genotype_needs_its_checksum(self):
        with self.assertRaises(TypeError):
            build(genotype=GENOTYPE.path)

    def test_a_missing_genotype_still_gives_a_sketch(self):
        self.assertEqual(set(build(genotype=None).retained), {"sketch", "metrics", "versions"})

    def test_the_command_does_not_name_the_genotype_file(self):
        self.assertNotIn("LAB-1", build().targets["identity"].spec)

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["identity"].spec

        self.assertNotEqual(command(), command(min_sites=50))
        self.assertEqual(command(), command(resources=Resources(memory="8g")))
