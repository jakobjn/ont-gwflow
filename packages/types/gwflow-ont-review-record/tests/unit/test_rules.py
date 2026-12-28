"""What can be said about a missing decision in a job log."""

import unittest

from gwflow_ont_review_record import broken_rules


class ReviewTests(unittest.TestCase):
    def test_decisions_cover_both_kinds_of_entries_and_the_message_names_neither(self):
        record = {"page": {"must_decide": ["karyotype", "small_1"]}, "signatures": [],
                  "variants": [{"id": "small_1", "decision": "leave_out", "comment": " "}], "findings": []}
        def check_message(expected):
            problem, = broken_rules(record)
            self.assertTrue(problem.startswith(expected), problem)
            self.assertNotIn("small_1", problem)
            self.assertNotIn("karyotype", problem)

        check_message("2 entries")
        record["findings"].append({"id": "karyotype", "decision": "leave_out", "comment": "Already known."})
        check_message("1 entry")
        record["variants"][0]["comment"] = "Unrelated to the referral."
        self.assertEqual(list(broken_rules(record)), [])
