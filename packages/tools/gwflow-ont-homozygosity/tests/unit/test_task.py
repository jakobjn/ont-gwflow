import unittest

from gwflow_ont_homozygosity import HomozygosityParameters, Resources, homozygosity, homozygosity_loci
from gwflow_ont_samples import Callset

VALUES = {"min_length": 5_000_000, "max_gap": 1_000_000, "max_break": 100_000, "min_snvs": 1000, "allele_frequency": 0.4, "genotype_error": 30, "imprinted_chromosomes": ["chr15"]}
CONTIGS = {"chr1": 1000, "chrX": 500, "chrY": 100, "chrM": 10}


def build(callset=Callset("S1.A3", "/phase/calls.vcf.gz", "/phase/calls.vcf.gz.tbi"), karyotype="/align/karyotype.json", cnvs="/cnv/cnvs.json", contigs=CONTIGS,
          resources=Resources(), image="/local/example.sif", **values):
    return homozygosity(callset=callset, karyotype=karyotype, cnvs=cnvs, contigs=contigs, parameters=HomozygosityParameters(**VALUES | values), resources=resources, image=image)


class HomozygosityTests(unittest.TestCase):
    def test_the_loci_are_the_chromosomes_that_can_have_two_copies(self):
        self.assertEqual([(locus.name, locus.regions) for locus in homozygosity_loci(CONTIGS)], [("chr1", [("chr1", 0, 1000)]), ("chrX", [("chrX", 0, 500)])])

    def test_validate_before_submission(self):
        for options in ({"min_length": 0}, {"max_gap": 1.5}, {"max_break": 0}, {"min_snvs": True}, {"allele_frequency": 1.0}, {"genotype_error": 0}, {"imprinted_chromosomes": "chr15"},
                        {"karyotype": None}, {"cnvs": None}, {"contigs": {"chrM": 10}}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for options in ({"callset": "/calls.vcf.gz"}, {"resources": {"memory": "1g"}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                build(**options)

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        def command(**options):
            return build(**options).targets["find"].spec

        changes = {"min_length": 1, "max_gap": 1, "max_break": 1, "min_snvs": 1, "allele_frequency": 0.5, "genotype_error": 1, "imprinted_chromosomes": []}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
        self.assertEqual(set(build().retained), {"result", "versions"})
