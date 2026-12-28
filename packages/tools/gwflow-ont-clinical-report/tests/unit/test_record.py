"""What two people can sign, and which records are refused."""

import copy
import unittest

from gwflow_ont_clinical_report import review_problems


def variant(name="v1", **fields):
    return {"id": name, "chromosome": "chr20", "position": 100123, "end": 100123, "mate": None, "type": None, "duplicated": None, "length": 1, "reference": "A", "alternative": "G",
            "decision": "report", "comment": "It explains the seizures.", "about_question": True, "name_parents": None} | fields


INVERSION = variant("sv_inv", position=5000, end=905000, type="INV", length=900000, reference="N", alternative="<INV>")
TRANSLOCATION = variant("sv_bnd", position=5000, end=5000, mate={"chromosome": "chr9", "position": 130713016}, type="BND", length=None, reference="N", alternative="N[chr9:130713016[")
DUPLICATION = variant("sv_dup", position=5000, end=25000, type="DUP", length=20000, reference="N", alternative="<DUP>")
DEPTH = variant("depth_DEL_chr1_990000_1405000", chromosome="chr1", position=990000, end=1405000, type="DEL", length=415000, reference="N", alternative="<DEL>")
LONG_INSERTION = variant("sv_ins", type="INS", length=6000, alternative=None)
SECOND_COPY = variant("sv_copy", type="INS", duplicated=[98001, 104000], length=6000, alternative=None)
REPEAT = {"id": "repeats/HTT/1", "summary": "The longer copy has 45 repeats.", "decision": "report", "comment": "It explains the movements.", "about_question": True, "name_parents": None}


PAGE = {"candidates": 23456, "shown": 187, "parents": [], "secondary_findings": False, "must_decide": [], "facts": "a" * 64}


def record(**fields):
    return {
        "schema_version": 3, "sample": "S1", "runs": {}, "release": {}, "results": {}, "quality": [],
        "page": PAGE,
        "sample_id": "LAB-1", "conclusion": ["Nothing explains the symptoms."], "variants": [], "findings": [],
        "signatures": [{"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""},
                       {"name": "Bo Sample", "staff_id": "BS2", "signed_on": "2026-12-21", "comment": ""}]} | fields


class ReviewRecordTests(unittest.TestCase):
    def test_a_variant_without_a_genotype_and_a_finding_can_be_signed(self):
        for entry in (variant(), INVERSION, TRANSLOCATION, DUPLICATION, DEPTH, LONG_INSERTION, SECOND_COPY):
            self.assertEqual(review_problems(record(variants=[entry])), [], entry["id"])
        self.assertEqual(review_problems(record(findings=[REPEAT])), [])

    def test_a_record_of_the_first_version_is_refused_with_one_reason(self):
        """It has no place for an end or a mate, and none for a finding of a module."""
        old = {"schema_version": 1, "sample": "S1", "sample_id": "LAB-1", "runs": {}, "release": {}, "results": {}, "quality": [], "candidates": [], "signatures": []}
        problem, = review_problems(old)
        self.assertIn("written for version 1 of the review record, and this release needs version 3", problem)
        self.assertIn("review/unsigned.json", problem)
        for other in (None, "3", 2, 4, True):
            problem, = review_problems(record(schema_version=other))
            self.assertIn("needs version 3", problem)

    def test_what_the_clinician_has_to_read_cannot_be_missing(self):
        cases = {
            "conclusion must not be empty": record(conclusion=[]),
            "variant 1 is reported without a comment": record(variants=[variant(comment="")]),
            "finding 1 is reported without a comment": record(findings=[REPEAT | {"comment": ""}]),
        }
        for problem, document in cases.items():
            with self.subTest(problem):
                self.assertIn(problem, "\n".join(review_problems(document)))
        self.assertEqual(review_problems(record(variants=[variant(comment="", decision="leave_out")])), [])

    def test_the_reviewers_decide_whether_a_report_names_a_parent(self):
        page = PAGE | {"parents": ["mother"]}
        for entry, field in ((variant(), "variants"), (REPEAT, "findings")):
            for decided in (True, False):
                self.assertEqual(review_problems(record(page=page, **{field: [entry | {"name_parents": decided}]})), [])
            problem, = review_problems(record(page=page, **{field: [entry]}))
            self.assertIn("name_parents must be true or false", problem)
            self.assertEqual(review_problems(record(page=page, **{field: [entry | {"decision": "leave_out"}]})), [])
            problem, = review_problems(record(**{field: [entry | {"name_parents": True}]}))
            self.assertIn("no parent was compared", problem)

    def test_a_finding_beside_the_question_needs_the_consent_of_the_patient(self):
        for entry, field in ((variant(), "variants"), (REPEAT, "findings")):
            beside = record(**{field: [entry | {"about_question": False}]})
            problem, = review_problems(beside)
            self.assertIn("is reported, but it is not about the question of the referral, and the patient has not agreed to such findings", problem)
            self.assertEqual(review_problems(beside | {"page": PAGE | {"secondary_findings": True}}), [])
            # What is left out reaches nobody. The pipeline does not guess what the reviewers did not state.
            self.assertEqual(review_problems(record(**{field: [entry | {"about_question": False, "decision": "leave_out"}, ]})), [])
            self.assertEqual(review_problems(record(**{field: [entry | {"about_question": None, "decision": "leave_out"}]})), [])
            for consent in (True, False):
                problem, = review_problems(record(page=PAGE | {"secondary_findings": consent}, **{field: [entry | {"about_question": None}]}))
                self.assertIn("about_question must be true or false", problem)

    def test_what_needs_a_decision_is_counted_and_not_named(self):
        """Other users can read the message."""
        page = PAGE | {"must_decide": ["karyotype", "v1", "v2"]}
        karyotype = {"id": "karyotype", "summary": "The depth of the reads fits the karyotype 47,XXY.", "decision": "report", "comment": "It explains the referral.", "about_question": True, "name_parents": None}
        left_out = {"decision": "leave_out", "comment": "The variant is on the other copy."}
        for variants, findings, number in (([], [], "3 entries that need a decision have none, or no reason"), ([variant()], [], "2 entries"), ([variant()], [karyotype], "1 entry that needs a decision has none"),
                                           ([variant(), variant("v2", **left_out | {"comment": " "})], [karyotype], "1 entry"), ([variant(), variant("v3")], [karyotype], "1 entry")):
            with self.subTest(number):
                problem, = review_problems(record(page=page, variants=variants, findings=findings))
                self.assertTrue(problem.startswith(number), problem)
                for name in ("karyotype", "v1", "v2", "47"):
                    self.assertNotIn(name, problem)
        self.assertEqual(review_problems(record(page=page, variants=[variant(), variant("v2", **left_out)], findings=[karyotype])), [])
        self.assertEqual(review_problems(record(page=page, variants=[variant(**left_out), variant("v2", **left_out)], findings=[karyotype | left_out])), [])

    def test_a_mistake_of_a_person_is_named(self):
        same = [variant(), variant(decision="leave_out")]
        cases = {
            "variant 2 is in the record twice": record(variants=same),
            "finding 2 is in the record twice": record(findings=[REPEAT, REPEAT]),
            "variants[0].decision must be one of report, leave_out": record(variants=[variant(decision="")]),
            "variants[0] lacks end": record(variants=[{name: value for name, value in variant().items() if name != "end"}]),
            "variants[0].mate lacks position": record(variants=[TRANSLOCATION | {"mate": {"chromosome": "chr9"}}]),
            "variants[0].duplicated has 3 entries, more than the 2 allowed": record(variants=[SECOND_COPY | {"duplicated": [98001, 100000, 104000]}]),
            "same staff ID": record(signatures=[dict(entry, staff_id="AE1") for entry in record()["signatures"]]),
        }
        for problem, document in cases.items():
            with self.subTest(problem):
                before = copy.deepcopy(document)
                self.assertIn(problem, "\n".join(review_problems(document)))
                self.assertEqual(document, before)


if __name__ == "__main__":
    unittest.main()
