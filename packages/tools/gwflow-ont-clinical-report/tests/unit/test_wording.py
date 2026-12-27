"""The words of the documents against the contracts that they explain, and the invented files that the other tests use."""

import re
import runpy
import unittest
from importlib.resources import files

import review_files

WORDING = runpy.run_path(str(files("gwflow_ont_clinical_report") / "wording.py"))
COMPLEMENT = str.maketrans("ACGT", "TGCA")


class WordingTests(unittest.TestCase):
    def test_every_name_of_the_contracts_has_words(self):
        """A name without words would still be shown, but only as it is, and a clinician cannot read that."""
        for name, contract in review_files.EXPLAINED.items():
            with self.subTest(name):
                self.assertEqual(set(contract), set(WORDING[name]))

    def test_what_the_report_leaves_out_about_the_parents_is_still_written_in_the_same_words(self):
        """The report shows every limitation of the comparison except for a few, which it knows by their text."""
        for_reviewers = review_files.constant("gwflow_ont_clinical_report", "report.py", "FOR_REVIEWERS")
        self.assertLess(set(for_reviewers), set(review_files.LIMITS_OF_FAMILY))

    def test_a_share_never_says_none_or_all_if_that_is_not_exact(self):
        percent = WORDING["percent"]
        self.assertEqual([percent(share) for share in (0, 1, 0.99999, 0.00001, 0.9949, 0.31)], ["0%", "100%", "more than 99.99%", "less than 0.01%", "99.49%", "31%"])


class InventedTests(unittest.TestCase):
    """The documents are only read as they will be if the invented files are like real ones."""

    def test_the_files_fit_their_schemas(self):
        for case in (review_files.normal, review_files.nothing, review_files.hard, review_files.hostile):
            with self.subTest(case.__name__):
                self.assertEqual(review_files.misfits(case()), [])
        for state, missing in ("compared", {}), ("compared", {"mother": "closed"}), ("withheld", {}), ("not_compared", {"mother": "not_listed", "father": "stopped"}):
            with self.subTest(state=state, missing=missing):
                self.assertEqual(review_files.misfits(review_files.nothing(), more=review_files.family_results(state, missing=missing)), [])

    def test_the_alleles_fit_the_strand_and_the_name_of_the_change(self):
        """A reader checks exactly this: a gene on the minus strand has the other bases of the pairs in its name."""
        checked = 0
        for candidate in review_files.normal(others=0).candidates:
            for gene in candidate["genes"] if candidate["variant"] else ():
                for transcript in gene["transcripts"]:
                    if named := re.search("([ACGT])>([ACGT])$", transcript["hgvsc"] or ""):
                        minus = review_files.GENES[gene["gene_name"]][4] == "-"
                        alleles = [candidate["variant"]["reference"], candidate["variant"]["alternative"]]
                        self.assertEqual([allele.translate(COMPLEMENT) if minus else allele for allele in alleles], [*named.groups()], candidate["id"])
                        checked += 1
        self.assertGreaterEqual(checked, 5)

    def test_the_genome_has_the_reference_allele_of_every_small_variant(self):
        invented = review_files.normal()
        genome = review_files.genome(invented.records)
        small = [record for record in invented.records if set(record[3]) <= set("ACGT")]
        self.assertGreater(len(small), 300)
        for contig, position, _, reference, *_ in small:
            self.assertEqual(genome[contig][position - 1:position - 1 + len(reference)], reference)


if __name__ == "__main__":
    unittest.main()
