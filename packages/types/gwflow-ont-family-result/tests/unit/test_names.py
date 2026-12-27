"""The README explains every name that the files can have, so that a reader finds each of them."""

import re
import unittest
from pathlib import Path

import gwflow_ont_family_result as contract
from gwflow_ont_family_result import FAMILY_SCHEMA, FamilyResult

README = Path(__file__).resolve().parents[2].joinpath("README.md").read_text()
FILES = {name: f"/results/{name}" for name in ("origins", "origins_tbi", "new_variants", "joint_calls")}


class NameTests(unittest.TestCase):
    def test_the_readme_explains_every_name(self):
        explained = {name for text in re.findall("`([^`]+)`", README) for name in re.split("[^A-Za-z_]+", text)}
        for names in ("STATES", "CAUSES", "ORIGINS", "ANSWERS", "NOTES", "COPY_BY", "KINDS", "INFO", "NEW_COLUMNS", "JOINT_COLUMNS"):
            with self.subTest(names=names):
                self.assertEqual({*getattr(contract, names)} - explained, set())

    def test_a_description_fits_into_a_vcf_header(self):
        for name, (number, kind, description) in contract.INFO.items():
            with self.subTest(name=name):
                self.assertRegex(name, "^[A-Z_]+$")
                self.assertIn(number, ("0", "1", "2", "3", "."))
                self.assertEqual(kind == "Flag", number == "0")
                self.assertNotRegex(description, '["\\\\\n]')

    def test_the_other_files_are_there_together_or_not_at_all(self):
        self.assertIsNone(FamilyResult("S1.A3", "/results/family").origins)
        self.assertEqual(FamilyResult("S1.A3", "/results/family", **FILES).joint_calls, "/results/joint_calls")
        for name in FILES:
            with self.subTest(name=name), self.assertRaises(ValueError):
                FamilyResult("S1.A3", "/results/family", **FILES | {name: None})
        with self.assertRaises(ValueError):
            FamilyResult("S1.A3", None, **FILES)

    def test_the_schema_has_the_same_names(self):
        found = FAMILY_SCHEMA["properties"]
        self.assertEqual(found["state"]["enum"], [*contract.STATES])
        self.assertEqual(found["origins"]["items"]["properties"]["origin"]["enum"], [*contract.ORIGINS])
        self.assertEqual(found["parents"]["items"]["properties"]["reason"]["properties"]["cause"]["enum"], [*contract.CAUSES])


if __name__ == "__main__":
    unittest.main()
