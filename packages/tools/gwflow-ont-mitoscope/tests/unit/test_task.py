import unittest

from gwflow_ont_mitoscope import MitoscopeParameters, MitoscopeReference, Resources, mitoscope, mitoscope_loci
from gwflow_ont_samples import AlignedSample

VALUES = {"min_kmers": 2500, "max_unaligned": 200, "max_methylated": 0.5, "min_mapping_quality": 20, "min_base_quality": 20, "max_indel_quality": 30,
          "min_deletion_length": 25, "min_indel_share": 0.1, "min_snv_share": 0.0005, "sure_snv_share": 0.0025, "homopolymer_length": 5,
          "min_depth": 3, "min_reported_share": 0.05}
FILES = "genome.fa", "genome.fa.fai", "MT.fasta", "MT.kmc_pre", "MT.kmc_suf"


def build(changes={}, **options):
    return mitoscope(**{"sample": AlignedSample("S1.A3", "a.bam", "a.bam.bai"), "reference": MitoscopeReference(*FILES),
                        "parameters": MitoscopeParameters(**VALUES | changes), "image": "/local/example.sif"} | options)


class MitoscopeTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for name, value in {"min_kmers": 0, "max_unaligned": -1, "max_methylated": 1.5, "min_base_quality": "20", "min_reported_share": 0.0, "min_depth": True}.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                build({name: value})
        with self.assertRaises(ValueError):
            build(image="relative.sif")
        with self.assertRaises(ValueError):
            MitoscopeReference(*FILES[:4], None)
        with self.assertRaises(TypeError):
            build(sample="a.bam")

    def test_only_what_matters_changes_the_command(self):
        spec = build().targets["call"].spec
        for name, value in {"min_reported_share": 0.1, "min_depth": 5, "min_kmers": 1000}.items():
            self.assertNotEqual(spec, build({name: value}).targets["call"].spec)
        self.assertEqual(spec, build(resources=Resources(memory="8g")).targets["call"].spec)
        self.assertIn("umask o=", spec)

    def test_every_gene_of_the_mitochondrial_genome_is_named(self):
        small, large, origin = mitoscope_loci()
        self.assertEqual(small.genes, large.genes)
        self.assertEqual([len(set(small.genes)), len(origin.genes)], [37, 0])
        self.assertEqual([locus.name for locus in (small, large, origin)], ["small_variants", "large_deletions", "origin"])
