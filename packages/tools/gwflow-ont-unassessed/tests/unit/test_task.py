import unittest

from gwflow_ont_module_result import Locus
from gwflow_ont_unassessed import Resources, UnassessedModule, unassessed_modules

LOCUS = Locus("GENE1", "The copies of GENE1", ["GENE1"], decides=())


def build(sample="S1", modules={"copies": UnassessedModule([LOCUS], "always", "Never.")}, resources=Resources(), image="/local/example.sif", after=None):
    return unassessed_modules(sample=sample, modules=modules, after=after, resources=resources, image=image)


class UnassessedTests(unittest.TestCase):
    def test_a_module_needs_loci_a_cause_and_a_reason(self):
        for options in (([], "always", "Never."), ([{"name": "GENE1"}], "always", "Never."), ([LOCUS], "gate_failed", "No reads."), ([LOCUS], "always", "")):
            with self.subTest(options=options), self.assertRaises(ValueError):
                UnassessedModule(*options)

    def test_validate_before_submission(self):
        for options in ({"sample": ""}, {"modules": {}}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for options in ({"modules": {"copies": "Never."}}, {"resources": {"memory": "1g"}}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                build(**options)

    def test_each_module_has_a_result_of_its_name(self):
        self.assertEqual(set(build().retained), {"copies", "versions"})

    def test_it_can_wait_for_a_result_of_the_sample(self):
        for after, inputs in ((None, []), ("/phase/calls.vcf.gz.tbi", ["/phase/calls.vcf.gz.tbi"])):
            task = build(after=after)
            self.assertEqual([str(path) for path in task.inputs], inputs)
            self.assertEqual([str(path) for path in task.targets["write"].inputs], inputs)
