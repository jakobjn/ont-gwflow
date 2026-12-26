"""The README explains every name that the files can have, and the schemas know the same names."""

import re
import unittest
from pathlib import Path

import gwflow_ont_ranked_candidates as contract
from gwflow_ont_ranked_candidates import CANDIDATE_SCHEMA, RANKING_SCHEMA, RankedCandidates

README = Path(__file__).resolve().parents[2].joinpath("README.md").read_text()
FILES = {name: f"/results/{name}" for name in ("candidates", "ranking", "variants", "variants_tbi")}


class NameTests(unittest.TestCase):
    def test_the_readme_explains_every_name(self):
        explained = {name for text in re.findall("`([^`]+)`", README) for name in re.split("[^A-Za-z0-9_]+", text)}
        for names in ("KINDS", "RULES", "TOOL_STATES", "FREQUENCY_STATES", "READS", "UNITS", "MATCHES", "PARTNER_PHASES", "NOT_RANKED", "NOT_USED", "TRANSCRIPT_CHOICES", "INFO"):
            with self.subTest(names=names):
                self.assertEqual({*getattr(contract, names)} - explained, set())

    def test_a_description_fits_into_a_vcf_header(self):
        for name, (number, kind, description) in contract.INFO.items():
            with self.subTest(name=name):
                self.assertRegex(name, "^[A-Z_]+$")
                self.assertIn(number, ("1", "."))
                self.assertIn(kind, ("String", "Integer"))
                self.assertNotRegex(description, '["\\\\\n]')

    def test_the_schemas_have_the_same_names(self):
        fields, gene = CANDIDATE_SCHEMA["properties"], CANDIDATE_SCHEMA["$defs"]["gene"]["properties"]
        frequency, tool = (fields[name]["items"]["properties"] for name in ("frequencies", "tools"))
        for names, allowed in (
            (contract.KINDS, fields["kind"]["enum"]), (contract.FREQUENCY_STATES, frequency["state"]["enum"]), (contract.READS, frequency["reads"]["enum"]),
            (contract.UNITS, [unit for unit in frequency["unit"]["enum"] if unit]), (contract.MATCHES, frequency["match"]["properties"]["rule"]["enum"]),
            (contract.TOOL_STATES, tool["state"]["enum"]), (contract.PARTNER_PHASES, gene["partners"]["items"]["properties"]["phase"]["enum"]),
            (contract.TRANSCRIPT_CHOICES, gene["transcripts"]["items"]["properties"]["choice"]["enum"]), (contract.NOT_RANKED, RANKING_SCHEMA["properties"]["not_ranked"]["required"]),
            (contract.NOT_USED, RANKING_SCHEMA["properties"]["not_used"]["items"]["properties"]["what"]["enum"]),
        ):
            self.assertEqual([*names], allowed)

    def test_a_missing_file_is_refused(self):
        self.assertEqual(RankedCandidates("S1.A3", **FILES).ranking, "/results/ranking")
        for name in FILES:
            with self.subTest(name=name), self.assertRaises(ValueError):
                RankedCandidates("S1.A3", **FILES | {name: None})


if __name__ == "__main__":
    unittest.main()
