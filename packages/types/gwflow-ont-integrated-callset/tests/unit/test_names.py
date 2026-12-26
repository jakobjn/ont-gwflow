"""The README explains every name that the files can have, so that a reader finds each of them."""

import json
import re
import unittest
from pathlib import Path

import gwflow_ont_integrated_callset as contract
from gwflow_ont_integrated_callset import FINDINGS_SCHEMA, IntegratedCallset

README = Path(__file__).resolve().parents[2].joinpath("README.md").read_text()
FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}


class NameTests(unittest.TestCase):
    def test_the_readme_explains_every_name(self):
        explained = {name for text in re.findall("`([^`]+)`", README) for name in re.split("[^A-Za-z_]+", text)}
        for names in ("CLASSES", "ZYGOSITIES", "WHY_CHECK", "QUESTIONS", "REASONS", "INFO", "GENE_COLUMNS", "UNANSWERED_COLUMNS"):
            with self.subTest(names=names):
                self.assertEqual({*getattr(contract, names)} - explained, set())

    def test_a_description_fits_into_a_vcf_header(self):
        for name, (number, kind, description) in contract.INFO.items():
            with self.subTest(name=name):
                self.assertRegex(name, "^[A-Z_]+$")
                self.assertIn(number, ("1", "."))
                self.assertIn(kind, ("String", "Integer", "Float"))
                self.assertNotRegex(description, '["\\\\\n]')

    def test_a_missing_file_is_refused(self):
        self.assertEqual(IntegratedCallset("S1.A3", **FILES).genes, "/results/genes")
        for name in FILES:
            with self.subTest(name=name), self.assertRaises(ValueError):
                IntegratedCallset("S1.A3", **FILES | {name: None})

    def test_the_schema_is_valid_json_with_the_classes(self):
        self.assertEqual(json.loads(json.dumps(FINDINGS_SCHEMA))["$defs"]["locus"]["properties"]["decides"]["items"]["enum"], [*contract.CLASSES])


if __name__ == "__main__":
    unittest.main()
