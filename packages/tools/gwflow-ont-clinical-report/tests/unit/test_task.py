"""The two Tasks, their commands, and what they refuse before submission."""

import unittest

from gwflow_ont_clinical_report import NEEDED, Alignment, Genome, PageLimits, Release, ReportParameters, Resources, ReviewParameters, SignedReview, clinical_report, review_bundle
from gwflow_ont_samples import Run

IMAGE = "/local/example.sif"
LONGEST_ARGUMENT = 131_072  # Linux allows no longer argument, and each program is one.
RELEASE = Release(pipeline="1.2.0", science_profile=7, reference_bundle="GRCh38_test")
RUNS = [Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2", ())]
RESULTS = {name: f"/results/{name}" for name in NEEDED}
LIMITS = {"best": 30, "of_group": 10, "new_variants": 20, "flank_bases": 500, "whole_bases": 5000}


def bundle(**changes):
    given = {"sample": "S1", "runs": {"R1": "a" * 64}, "results": RESULTS, "verdicts": ["align/verdict"], "referral": "/referral.json", "genome": Genome("/g.fa", "/g.fa.fai", "/genes.gff3.gz"),
             "parameters": ReviewParameters(RELEASE, PageLimits(**LIMITS), {"repeats": "Repeats"}), "image": IMAGE}
    return review_bundle(**given | changes)


def report(**changes):
    given = {"review": SignedReview("reviews/S1.json", "a" * 64, "LAB-1", RUNS), "unsigned": "/unsigned.json", "facts": "/facts.json", "results": RESULTS, "verdicts": ["align/verdict"],
             "parameters": ReportParameters(RELEASE), "image": IMAGE}
    return clinical_report(**given | changes)


class TaskTests(unittest.TestCase):
    def test_the_bundle_has_the_reads_of_the_parents_only_if_they_are_given(self):
        self.assertIn("reads.bam", bundle().targets["bundle"].outputs)
        self.assertNotIn("mother.bam", bundle().targets["bundle"].outputs)
        both = bundle(parents={"mother": Alignment("/m.bam", "/m.bai"), "father": Alignment("/f.bam", "/f.bai")}).targets["bundle"].outputs
        self.assertLessEqual({"mother.bam", "mother.bam.bai", "father.bam", "father.bam.bai"}, {*map(str, both)})

    def test_a_page_that_fails_does_not_read_the_alignment_for_its_checksum_again(self):
        targets = bundle().targets
        self.assertEqual({"checksums", "bundle"}, set(targets))
        self.assertNotIn("results/haplotag/bam", targets["bundle"].stage_as)
        self.assertIn("results/haplotag/bam", targets["checksums"].stage_as)

    def test_no_command_shows_what_people_wrote(self):
        """Other users can read the command of a job. The referral and the signed record reach the job as files."""
        command = report().targets["report"].spec
        for text in ("LAB-1", RUNS[0].run_id, "MinKNOW", RUNS[0].basecall_model, "reviews/"):
            self.assertNotIn(text, command)
        for target in (*bundle().targets.values(), *report().targets.values()):
            self.assertTrue(target.spec.startswith("umask o=\n"))
            # The messages can hold a name or a variant, so only a fixed sentence or a stated reason goes to the job log.
            self.assertIn("> messages.log 2>&1", target.spec)

    def test_each_program_fits_into_one_argument(self):
        for target in (*bundle().targets.values(), *report().targets.values()):
            self.assertLess(len(target.spec.encode()), LONGEST_ARGUMENT * 0.9)

    def test_resources_do_not_change_the_command(self):
        for task in (bundle, report):
            before, after = ([target.spec for target in task(resources=resources).targets.values()] for resources in (Resources(), Resources(memory="2g")))
            self.assertEqual(before, after)

    def test_a_bundle_with_a_wrong_input_is_refused_before_submission(self):
        without = {name: path for name, path in RESULTS.items() if name != "annotation/candidates"}
        for wrong, message in (({"results": without}, "needs these results too: annotation/candidates"), ({"verdicts": []}, "verdict of each gate"), ({"verdicts": ["other/verdict"]}, "verdict of each gate"),
                               ({"referral": None}, "referral"), ({"parents": {"aunt": Alignment("/a", "/b")}}, "mother"), ({"parents": {"mother": "/m.bam"}}, "mother"),
                               ({"results": RESULTS | {"../x": "/x"}}, "stage and output"), ({"genome": "/g.fa"}, "Genome"), ({"image": "relative.sif"}, "absolute")):
            with self.subTest(wrong=wrong), self.assertRaisesRegex((TypeError, ValueError), message):
                bundle(**wrong)

    def test_a_report_with_a_wrong_input_is_refused_before_submission(self):
        for wrong, message in (({"verdicts": []}, "verdict"), ({"verdicts": ["other/verdict"]}, "needs these results too: other/verdict"), ({"review": "reviews/S1.json"}, "SignedReview"),
                               ({"parameters": None}, "ReportParameters"), ({"resources": {"memory": "1g"}}, "Resources"), ({"image": "relative.sif"}, "absolute")):
            with self.subTest(wrong=wrong), self.assertRaisesRegex((TypeError, ValueError), message):
                report(**wrong)

    def test_a_value_without_a_meaning_is_refused(self):
        for make in (lambda: SignedReview("reviews/S1.json", "a" * 63, "LAB-1", RUNS), lambda: PageLimits(**LIMITS | {"best": 0}), lambda: PageLimits(**LIMITS | {"best": 1.5}),
                     lambda: Genome("/g.fa", "", "/genes"), lambda: Alignment("/m.bam", None)):
            with self.subTest(), self.assertRaises(ValueError):
                make()


if __name__ == "__main__":
    unittest.main()
