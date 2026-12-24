import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_somalier import IdentityParameters, IdentitySites, Resources, somalier_identity

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
SITES = IdentitySites("/bundle/sites.vcf.gz", "/bundle/genome.fa", "/bundle/genome.fa.fai")


def build(genotype="/delivery/LAB-1/LAB-1.vcf", min_sites=100, **options):
    return somalier_identity(alignment=ALIGNMENT, sites=SITES, genotype=genotype, parameters=IdentityParameters(min_sites),
                             **({"image": "/local/example.sif"} | options))


class IdentityTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_sites=0), lambda: build(min_sites="100"), lambda: build(min_sites=True),
                              lambda: IdentitySites("a.vcf.gz", "", "a.fa.fai"), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_the_genotype_is_an_input_only_if_there_is_one(self):
        staged = build().targets["identity"].stage_as
        self.assertEqual(staged["genotype.vcf"], "/delivery/LAB-1/LAB-1.vcf")
        task = build(genotype=None)
        self.assertEqual(task.targets["identity"].stage_as, {name: path for name, path in staged.items() if name != "genotype.vcf"})
        self.assertEqual(set(task.retained), {"sketch", "metrics", "versions"})

    def test_the_command_does_not_name_the_genotype_file(self):
        self.assertNotIn("LAB-1", build().targets["identity"].spec)

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["identity"].spec

        self.assertNotEqual(command(), command(min_sites=50))
        self.assertEqual(command(), command(resources=Resources(memory="8g")))
