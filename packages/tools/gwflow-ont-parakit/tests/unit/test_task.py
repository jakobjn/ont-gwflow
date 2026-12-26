import unittest

from gwflow_ont_parakit import ParakitParameters, ParakitReference, Resources, parakit, parakit_loci
from gwflow_ont_samples import AlignedSample

FILES = "graph.gfa", "nodes.tsv", "config.json", "clinvar.tsv"


def build(markers=20, **options):
    return parakit(**{"sample": AlignedSample("S1.A3", "a.bam", "a.bam.bai"), "reference": ParakitReference(*FILES),
                      "parameters": ParakitParameters(markers), "image": "/local/example.sif"} | options)


class ParakitTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for markers in (0, 1, "20", 20.0, True):
            with self.subTest(markers=markers), self.assertRaises(ValueError):
                ParakitParameters(markers)
        with self.assertRaises(ValueError):
            build(image="relative.sif")
        with self.assertRaises(ValueError):
            ParakitReference(*FILES[:3], None)
        with self.assertRaises(TypeError):
            build(sample="a.bam")

    def test_only_what_matters_changes_the_command(self):
        spec = build().targets["call"].spec
        self.assertNotEqual(spec, build(markers=30).targets["call"].spec)
        self.assertEqual(spec, build(resources=Resources(memory="8g")).targets["call"].spec)
        self.assertIn("umask o=", spec)

    def test_the_loci_are_about_the_gene(self):
        self.assertEqual([locus.name for locus in parakit_loci()], ["known_variants", "fusions"])
        self.assertEqual({gene for locus in parakit_loci() for gene in locus.genes}, {"CYP21A2"})
