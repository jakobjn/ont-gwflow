"""The unsigned review and the report on constructed results. The commands of the Tasks run here without Apptainer."""

import gzip
import hashlib
import json
import re
import shlex
import subprocess
import sys
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path

from gwflow_ont_clinical_report import (
    Acceptance, Release, ReportParameters, Resources, ReviewedCallset, SignedReview, clinical_report, unsigned_review,
)
from gwflow_ont_samples import REVIEW_SCHEMA, Run, review_problems, schema_problems

LAUNCH = "micromamba run -p /opt/conda/envs/runtime python "
IMAGE = "/local/example.sif"
MARK = "Not validated for clinical use"
RELEASE = Release(pipeline="1.2.0", science_profile=7, reference_bundle="GRCh38_test")
RUNS = [Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0",
            "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2", ())]
CALLS = """##fileformat=VCFv4.2
##CONFIRM=<ID=not_validated,Description="No class is validated, not even <small> ones.">
##CONFIRM=<ID=long,Description="It is long.">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	100	.	A	G	50	PASS	CALLERS=deepvariant,longcalld;MERGE=agree;ERROR_MODES=pileup,phased_consensus;ZYGOSITY=heterozygous	GT:GQ	0/1:50
chr1	200	.	C	T,G	50	PASS	.	GT:GQ	0/2:50
chr1	300	.	C	T	3	RefCall	.	GT:GQ	0/0:50
chr1	310	.	C	T	3	check	IMPRECISE;ERROR_MODES=read_signatures;CALLERS=sniffles2,cutesv,svpg;ZYGOSITY=contradiction;WHY_CHECK=one_error_mode,copies;CONFIRM=not_validated,long	GT:GQ	./1:50
chr1	320	.	C	T	50	PASS	ZYGOSITY=heterozygous	GT:PS	0|1:100
chr1	330	.	C	T	50	PASS	ZYGOSITY=heterozygous	GT:PS	0|1:330
chr1	340	.	C	T	.	MOSAIC;check	CALLERS=longcalld;ERROR_MODES=phased_consensus;ZYGOSITY=mosaic;WHY_CHECK=mosaic	GT	0/1
chr1	340	.	C	T	50	check	CALLERS=deepvariant;ERROR_MODES=pileup;ZYGOSITY=heterozygous;WHY_CHECK=one_error_mode	GT	0/1
chr21	350	.	C	T	50	PASS	ZYGOSITY=heterozygous	GT	0/1/.
chrX	400	.	G	GT	50	PASS	ZYGOSITY=hemizygous	GQ:GT	50:1
chrX	500	.	G	<INV>	.	.	END=900	GT:GQ	./.:.
chrX	600	.	G	<DEL>	.	.	END=900	GT:GQ	.:.
"""


def check(metric, outcome="pass", value=1, threshold=None, provisional=False, reason=None, action=None):
    return {"metric": metric, "value": value, "threshold": threshold or {"stop_below": 0}, "provisional": provisional, "outcome": outcome,
            "reason": reason, "action": action}


def verdict(*checks, outcome="pass", information=(), limitations=()):
    return {"schema_version": 1, "sample": "S1", "gate": "alignment", "outcome": outcome, "checks": list(checks) or [check("read_n50", value=9000)],
            "information": list(information), "limitations": list(limitations)}


def candidate(position=100, reference="A", alternative="G", decision="report", **fields):
    return {"callset": "small/vcf", "chromosome": "chr1", "position": position, "reference": reference, "alternative": alternative,
            "decision": decision, "comment": ""} | fields


def signature(name, staff_id, signed_on="2026-12-20", comment=""):
    return {"name": name, "staff_id": staff_id, "signed_on": signed_on, "comment": comment}


def validated(title, claimable=True, right=350, total=350, lower_bound=0.991477, reason=None):
    """A class of variants in an acceptance record, with a target for the sensitivity only."""
    return {"key": "a_class", "title": title, "claimable": claimable, "precision": None, "sensitivity": {
        "target": 0.99, "shown_by": "confirmed", "source": "VAL-1", "samples": 12, "right": right, "total": total, "no_call": 0, "lower_bound": lower_bound,
        "lower_bound_with_no_calls": lower_bound, "shown": claimable, "still_needed": 0 if claimable else 259, "reason": reason}}


LIMITS = "What was not assessed, and the limits of this report"
SIGNATURES = [signature("Ada Example", "AE1"), signature("Bo Sample", "BS2", "2026-12-21")]


def run(target, work, arguments=()):
    """Run the command of a target with the Python of this test."""
    assert target.spec.count(LAUNCH) == 2, target.spec
    return subprocess.run(["bash", "-ec", target.spec.replace(LAUNCH, f"{shlex.quote(sys.executable)} ")], cwd=work, text=True, capture_output=True)


def review(work, results):
    """The unsigned review of results, which are given as bytes by name."""
    task = unsigned_review(sample="S1", runs={"R1": "a" * 64}, release=RELEASE, results={name: f"/results/{name}" for name in results},
                           verdicts=[name for name in results if name.endswith("/verdict")], image=IMAGE)
    target = task.targets["review"]
    for staged, source in target.stage_as.items():
        Path(work, staged).parent.mkdir(parents=True, exist_ok=True)
        Path(work, staged).write_bytes(results[source.removeprefix("/results/")])
    completed = run(target, work)
    assert completed.returncode == 0, completed.stderr
    return json.loads(Path(work, "unsigned.json").read_text())


class UnsignedReviewTests(unittest.TestCase):
    def test_it_names_what_is_reviewed_and_lacks_only_what_the_reviewers_add(self):
        judged = json.dumps(verdict()).encode()
        with tempfile.TemporaryDirectory() as work:
            record = review(work, {"align/verdict": judged, "small/vcf": b"two"})
            self.assertTrue(json.loads(Path(work, "versions.json").read_text())["python"].startswith("3.12."))
        self.assertEqual(record["results"], {"align/verdict": hashlib.sha256(judged).hexdigest(), "small/vcf": hashlib.sha256(b"two").hexdigest()})
        self.assertEqual((record["sample"], record["runs"]), ("S1", {"R1": "a" * 64}))
        self.assertEqual(record["release"], {"pipeline": "1.2.0", "science_profile": 7, "reference_bundle": "GRCh38_test"})
        self.assertTrue(review_problems(record))
        self.assertEqual(review_problems(record | {"sample_id": "LAB-1", "signatures": SIGNATURES}), [])


    def test_the_reviewers_read_the_flags_of_every_gate_and_what_was_not_assessed(self):
        """Two of the four checks passed. The record names only the others."""
        first = verdict(check("read_n50"), check("karyotype", "flag", "47,XX,+21", action="Read karyotype.json."), outcome="flag",
                        limitations=["Nobody verified the identity."])
        second = verdict(check("snvs"), check("ti_tv_ratio", "not_assessed", None, reason="Too few variants"), outcome="flag") | {"gate": "variant calling"}
        with tempfile.TemporaryDirectory() as work:
            record = review(work, {"calls/verdict": json.dumps(second).encode(), "align/verdict": json.dumps(first).encode()})
        self.assertEqual(record["quality"], [
            {"gate": "alignment", "outcome": "flag", "limitations": ["Nobody verified the identity."], "not_passed": [
                {"metric": "karyotype", "value": "47,XX,+21", "outcome": "flag", "reason": None, "action": "Read karyotype.json."}]},
            {"gate": "variant calling", "outcome": "flag", "limitations": [], "not_passed": [
                {"metric": "ti_tv_ratio", "value": None, "outcome": "not_assessed", "reason": "Too few variants", "action": None}]}])

    def test_a_review_without_a_verdict_is_refused(self):
        for verdicts in ([], ["calls/verdict"]):
            with self.subTest(verdicts=verdicts), self.assertRaises(ValueError):
                unsigned_review(sample="S1", runs={}, release=RELEASE, results={"align/verdict": "/v"}, verdicts=verdicts, image=IMAGE)


class Page(HTMLParser):
    """What a reader finds in a report: the text of each section by its heading, the rows of all tables, and every tag with its attributes."""

    def __init__(self, text):
        super().__init__()
        self.title, self.sections, self.rows, self.tags, self._open = "", {}, [], [], []
        self.feed(text)
        self.close()

    def handle_starttag(self, tag, attributes):
        self.tags.append((tag, dict(attributes)))
        if tag not in ("meta", "br", "col"):
            self._open.append(tag)
        if tag == "section":
            self._text = ""
        if tag == "tr":
            self.rows.append([])
        if tag in ("td", "th"):
            self.rows[-1].append("")

    def handle_endtag(self, tag):
        assert self._open.pop() == tag, "The tags do not match"
        if tag == "h2":
            self._heading = self._last
        if tag == "section":
            self.sections[self._heading] = " ".join(self._text.split())

    def handle_data(self, data):
        self._last = data
        if self._open[-1:] == ["title"]:
            self.title += data
        if "section" in self._open:
            self._text += f" {data}"
            if self._open[-1] in ("td", "th"):
                self.rows[-1][-1] += data


def report(verdicts=None, candidates=(), signatures=SIGNATURES, change=lambda files: None, record_fields=None, **parameters):
    """Sign the review of constructed results, and write the report. Return the completed command, and the text of the report.

    `change` can change the files of the work directory after the record was checked.
    """
    verdicts = verdicts or {"align/verdict": verdict()}
    files = {name: json.dumps(document).encode() for name, document in verdicts.items()} | {"small/vcf": gzip.compress(CALLS.encode(), mtime=0)}
    with tempfile.TemporaryDirectory() as work:
        record = review(work, files) | {"sample_id": "LAB-1", "candidates": list(candidates), "signatures": signatures} | (record_fields or {})
        content = json.dumps(record).encode()
        Path(work, "signed.json").write_bytes(content)
        signed = SignedReview("reviews/S1.json", hashlib.sha256(content).hexdigest(), "LAB-1", RUNS)
        task = clinical_report(
            review=signed, unsigned="/results/unsigned.json",
            verdicts={name: f"/results/{name}" for name in verdicts}, callsets={"small/vcf": ReviewedCallset("/results/small/vcf", "Small variants")},
            parameters=ReportParameters(**{"release": RELEASE} | parameters), image=IMAGE)
        Path(work, "review.json").write_text(json.dumps({"identity": signed.identity, "files": {"record": str(Path(work, "signed.json"))}}))
        change(Path(work))
        completed = run(task.targets["report"], work)
        written = Path(work, "report.html")
        assert written.exists() == (completed.returncode == 0), completed.stderr
        return completed, written.read_text() if written.exists() else None


class ReportTests(unittest.TestCase):
    def page(self, **options):
        completed, text = report(**options)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(completed.stdout + completed.stderr, "")
        return Page(text)

    def assert_refused(self, message, **options):
        completed, _ = report(**options)
        self.assertEqual(completed.returncode, 1, completed.stderr)
        self.assertRegex(completed.stderr, message)
        for private in ("Ada", "Bo Sample", "LAB-1", "chr1"):
            self.assertNotIn(private, completed.stderr)

    def test_it_names_the_sample_the_release_the_reference_the_models_and_the_reviewers(self):
        page = self.page()
        everything = " ".join(page.sections.values())
        self.assertIn("LAB-1", page.title)
        for text in ("1.2.0", "GRCh38_test", RUNS[0].basecall_model, RUNS[0].modified_base_model, RUNS[0].run_id, "MinKNOW 25.09.16", "Ada Example", "BS2"):
            self.assertIn(text, everything)
        # The date is that of the last signature, and not the day on which the job ran.
        self.assertEqual(set(re.findall(r"\d{4}-\d{2}-\d{2}", report()[1])), {"2026-12-20", "2026-12-21"})
        self.assertIn("<p>Signed on 2026-12-21</p>", report()[1])

    def test_the_same_inputs_give_the_same_bytes(self):
        self.assertEqual(report()[1], report()[1])

    def test_every_flag_has_its_reason_and_a_missing_check_does_not_look_passed(self):
        checks = [check("read_n50", value=9000, threshold={"stop_below": 7600}, provisional=True),
                  check("contamination", "flag", 0.015, {"flag_above": 0.01, "stop_above": 0.02}, action="Confirm the variants."),
                  check("karyotype", "flag", "47,XX,+21", {"expected": ["46,XX", "46,XY"], "otherwise": "flag"}, action="Read karyotype.json."),
                  check("mapping", "not_assessed", None, reason="The bundle has no panel.", action="Supply it.")]
        judged = verdict(*checks, outcome="flag", information=[{"metric": "mean_depth", "value": 12.5, "reason": None},
                                                               {"metric": "yield_bases", "value": 38000000000, "reason": None}],
                         limitations=["The gate checks no relatives."])
        page = self.page(verdicts={"align/verdict": judged})
        self.assertIn(["mean depth", "12.5"], page.rows)
        rows = {row[1]: row for row in page.rows if row[0] in ("Flag", "Not assessed", "Passed")}
        self.assertEqual(rows["contamination"], ["Flag", "contamination", "0.015", "flag above 0.01; stop above 0.02",
                                                 "The value is outside the limits.", "Confirm the variants."])
        self.assertEqual(rows["karyotype"][::2], ["Flag", "47,XX,+21", "The value is not an expected one."])
        self.assertEqual(rows["mapping"][0::4], ["Not assessed", "The bundle has no panel."])
        self.assertEqual(rows["read N50"][0], "Passed")
        self.assertIn("(not validated)", rows["read N50"][3])
        self.assertNotIn("Every check passed", page.sections["Quality of the sample"])
        limits = page.sections[LIMITS]
        for text in ("The gate checks no relatives.", "The check of mapping was not assessed. The bundle has no panel.",
                     "have not been validated: read N50."):
            self.assertIn(text, limits)

    def test_what_the_pipeline_does_not_look_for_and_the_provisional_settings_are_listed(self):
        page = self.page(not_assessed=["the mitochondrial genome"], provisional={"intake": {"min_read_quality": 9.0}, "align": {"preset": "lr:hq"},
                                                                                   "phase": {"tiers": ["PASS", "check"]}})
        self.assertIn("Not assessed: the mitochondrial genome", page.sections[LIMITS])
        self.assertIn(["intake", "min read quality", "9.0"], page.rows)
        self.assertIn(["align", "preset", "lr:hq"], page.rows)
        self.assertIn(["phase", "tiers", "PASS, check"], page.rows)

    def test_a_result_that_the_report_cannot_show_is_named_and_not_passed_over(self):
        without = self.page().sections
        self.assertIn("only for the callsets in the next section. Every other kind", without[LIMITS])
        shown = self.page(not_shown={"cnv/cnvs": "Large copy-number variants"}).sections
        self.assertIn("Large copy-number variants: this report cannot show them. It does not say whether any were found, or what their callers could "
                      "not assess. Read the result cnv/cnvs.", shown[LIMITS])
        self.assertNotIn("only for the callsets in the next section. Every other kind", shown[LIMITS])
        self.assertIn("The section on the limits says what this report cannot show", shown["Reported variants"])

    def test_without_an_acceptance_record_every_part_has_the_mark(self):
        page = self.page(not_accepted="The acceptance record is for release 1.1.0.")
        self.assertGreater(len(page.sections), 4)
        for title, text in page.sections.items():
            self.assertTrue(text.startswith(f"{title} {MARK}. The acceptance record is for release 1.1.0."), text[:200])
        self.assertTrue(page.title.startswith(MARK))
        # Browsers print the head of this table again on every page.
        self.assertIn(f'<table class="pages" role="presentation"><thead><tr><td><p class="mark">{MARK}</p></td></tr></thead><tbody>', report()[1])

    def test_an_accepted_release_has_no_mark_and_names_its_record(self):
        completed, text = report(acceptance=Acceptance("ACC-7", "2027-03-01", [validated("Small deletions")]))
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertNotIn(MARK, text)
        page = Page(text)
        self.assertIn(["Acceptance record", "ACC-7, 2027-03-01"], page.rows)
        # The reader learns which kinds of variants were validated, and that nothing is known about the others.
        self.assertIn("This release was validated for these classes of variants: Small deletions. Nothing shows how well it finds any other kind",
                      page.sections["Reported variants"])
        self.assertIn(["Small deletions", "At least 99.14% (target 99%), 350 of 350 in 12 people", "No target was set"], page.rows)

    def test_a_class_that_was_not_validated_keeps_the_mark_in_every_part(self):
        """The evidence shows small deletions only, so no part of the report may read as if the others were validated too."""
        few = validated("Large deletions", claimable=False, right=40, total=40, lower_bound=0.927842, reason="Too few known variants.")
        none = validated("Copy-number variants", claimable=False, right=0, total=0, lower_bound=0.0, reason="No evidence counts.")
        page = self.page(acceptance=Acceptance("ACC-7", "2027-03-01", [validated("Small deletions"), few, none]))
        self.assertGreater(len(page.sections), 4)
        for title, text in page.sections.items():
            self.assertTrue(text.startswith(f"{title} {MARK}: Large deletions; Copy-number variants. The acceptance record covers only other classes."), text[:300])
        self.assertTrue(page.title.startswith(f"{MARK}: Large deletions; Copy-number variants"))
        self.assertIn("these classes of variants: Small deletions. Nothing", page.sections["Reported variants"])
        # The reader still sees what the evidence shows.
        self.assertIn(["Large deletions", "Not validated. Too few known variants. At least 92.78% (target 99%), 40 of 40 in 12 people", "No target was set"], page.rows)
        self.assertIn(["Copy-number variants", "Not validated. No evidence counts.", "No target was set"], page.rows)

    def test_a_reported_variant_is_taken_from_its_callset(self):
        page = self.page(candidates=[candidate(comment="Fits the referral"), candidate(200, "C", "G"), candidate(300, "C", "T", "leave_out"), candidate(310, "C", "T"),
                                     candidate(400, "G", "GT", chromosome="chrX")])
        rows = [row for row in page.rows if row[-2:-1] == ["Small variants"]]
        self.assertEqual(rows, [
            ["chr1:100 A > G", "heterozygous (GT 0/1)", "PASS", "deepvariant, longcalld", "pileup, phased consensus", "No rule applies", "Small variants", "Fits the referral"],
            ["chr1:200 C > G", "Not stated (GT 0/2)", "PASS", "Not stated", "Not stated", "No rule applies", "Small variants", ""],
            ["chr1:310 C > T", "contradiction (GT ./1)", "check: one error mode, copies", "sniffles2, cutesv, svpg", "read signatures", "not validated, long", "Small variants", ""],
            ["chrX:400 G > GT", "hemizygous (GT 1)", "PASS", "Not stated", "Not stated", "No rule applies", "Small variants", ""]])
        # The reader learns what each word means, and why another method has to confirm the variant.
        section = page.sections["Reported variants"]
        for text in ("contradiction: The genotype does not fit the number of copies there.", "one error mode: There is only one independent kind of evidence",
                     "hemizygous: It is on the only copy", "not validated: No class is validated, not even <small> ones.", "long: It is long."):
            self.assertIn(text, section)
        self.assertNotIn("mitochondrial", section)
        self.assertIn("the filter check marks a variant with only one kind, and one whose callers contradict each other", page.sections["Reported variants"])
        self.assertIn("left out: 1.", page.sections["Reported variants"])

    def test_a_variant_that_was_found_twice_and_one_on_three_copies(self):
        page = self.page(candidates=[candidate(340, "C", "T"), candidate(350, "C", "T", chromosome="chr21")])
        self.assertEqual([row[:3] for row in page.rows if row[-2:-1] == ["Small variants"]], [
            ["chr1:340 C > T", "mosaic (GT 0/1)", "MOSAIC;check: mosaic"], ["chr1:340 C > T", "heterozygous (GT 0/1)", "check: one error mode"],
            ["chr21:350 C > T", "heterozygous (GT 0/1/.)", "PASS"]])
        self.assertNotIn("left out", page.sections["Reported variants"])

    def test_a_variant_with_a_phase_names_its_block(self):
        """Without the block, the same genotype in two variants looks as if both were on the same copy."""
        page = self.page(candidates=[candidate(320, "C", "T"), candidate(330, "C", "T")])
        self.assertEqual([row[1] for row in page.rows if row[-2:-1] == ["Small variants"]], ["heterozygous (GT 0|1, phase block 100)", "heterozygous (GT 0|1, phase block 330)"])
        self.assertIn("Nothing is known about the copies of two variants in different blocks", page.sections["Reported variants"])
        self.assertNotIn("different blocks", self.page(candidates=[candidate()]).sections["Reported variants"])

    def test_a_variant_that_the_sample_does_not_have_is_not_reported(self):
        for wrong in (candidate(101), candidate(alternative="T"), candidate(reference="C"), candidate(300, "C", "T"), candidate(200, "C", "T"),
                      candidate(chromosome="chr2")):
            with self.subTest(wrong=wrong):
                self.assert_refused("Candidate 2 of the review record is not a variant of this sample in small/vcf", candidates=[candidate(), wrong])
        self.assert_refused("Candidate 1 of the review record is from other/vcf", candidates=[candidate(callset="other/vcf")])

    def test_a_variant_without_a_genotype_is_refused_for_that_reason(self):
        """The callers did find it, so nobody may read that the sample does not have it."""
        for position, alternative in (500, "<INV>"), (600, "<DEL>"):
            unknown = candidate(position, "G", alternative, chromosome="chrX")
            with self.subTest(alternative=alternative):
                self.assert_refused("Candidate 1 of the review record has no genotype in small/vcf, so this report cannot show it.", candidates=[unknown])
                self.assertIn("left out: 1.", self.page(candidates=[unknown | {"decision": "leave_out"}]).sections["Reported variants"])

    def test_without_a_reported_variant_the_report_does_not_read_as_negative(self):
        text = self.page().sections["Reported variants"]
        self.assertIn("The reviewers reported no variant from the callsets that this report can show.", text)
        self.assertIn("is not excluded", text)

    def test_results_that_changed_after_the_signatures_are_not_reported(self):
        def another_verdict(work):
            Path(work, "results/align/verdict").write_text(json.dumps(verdict(check("read_n50", value=8000))))

        def another_review(work):
            unsigned = json.loads(Path(work, "unsigned.json").read_text())
            unsigned["results"] = unsigned["results"] | {"align/bam": "b" * 64}
            Path(work, "unsigned.json").write_text(json.dumps(unsigned))

        def another_record(work):
            Path(work, "signed.json").write_text(Path(work, "signed.json").read_text() + " ")

        self.assert_refused("not the ones that were reviewed: align/verdict. Review the sample again", change=another_verdict)
        self.assert_refused("not the ones that were reviewed: align/bam. Review the sample again", change=another_review)
        self.assert_refused("The review record changed after this report was planned", change=another_record)
        self.assert_refused("signed for another sample, other sequencing runs, or another release", record_fields={"runs": {"R1": "c" * 64}})
        self.assert_refused("`quality` of the review record is not what the pipeline wrote", record_fields={"quality": []})

    def test_a_stopped_sample_gets_no_report(self):
        for outcome in ("stop", "unknown"):
            self.assert_refused("A quality gate stopped this sample", verdicts={"align/verdict": verdict(outcome=outcome)})
        self.assert_refused("A quality gate stopped this sample", verdicts={"align/verdict": verdict(check("read_n50", "stop"), outcome="flag")})

    def test_what_people_wrote_cannot_change_the_report(self):
        plain = self.page(candidates=[candidate(comment="x")], not_assessed=["x"])
        attack = """</td></table></section><script src="https://example.org/x.js">alert(1)</script><img src=x onerror=alert(1)>"'&lt;$(id)`id`"""
        people = [signature(f"Ada {attack}", f"A {attack}", comment=attack), signature("Bo", "BS2", comment="\u202egnp.\x07\x1b[2J")]
        page = self.page(candidates=[candidate(comment=attack)], signatures=people, not_assessed=[attack], not_accepted=attack)
        self.assertEqual(page.tags, plain.tags)
        self.assertIn([f"Ada {attack}", f"A {attack}", "2026-12-20", attack], page.rows)
        self.assertIn(["Bo", "BS2", "2026-12-20", "\ufffdgnp.\ufffd\ufffd[2J"], page.rows)

    def test_it_needs_no_network_and_runs_nothing(self):
        text = report(candidates=[candidate()], provisional={"align": {"preset": "lr:hq"}})[1]
        page = Page(text)
        self.assertFalse({tag for tag, _ in page.tags} & {"script", "link", "a", "img", "iframe", "object", "embed", "form", "base"})
        for _, attributes in page.tags:
            self.assertFalse(attributes.keys() & {"src", "href", "action", "style"} or any(name.startswith("on") for name in attributes))
        self.assertNotRegex(text, r"https?:|//|url\(|@import")
        self.assertIn(("meta", {"http-equiv": "Content-Security-Policy", "content": "default-src 'none'; style-src 'unsafe-inline'"}), page.tags)

    def test_the_command_shows_nothing_that_people_wrote(self):
        task = clinical_report(review=SignedReview("reviews/S1.json", "a" * 64, "LAB-1", RUNS), unsigned="/u", verdicts={"align/verdict": "/v"},
                               callsets={}, parameters=ReportParameters(RELEASE), image=IMAGE)
        command = task.targets["report"].spec
        for text in ("LAB-1", RUNS[0].run_id, "MinKNOW", RUNS[0].basecall_model, "reviews/"):
            self.assertNotIn(text, command)
        self.assertTrue(command.startswith("umask o=\n"))

    def test_wrong_use_is_refused_before_submission(self):
        signed = SignedReview("reviews/S1.json", "a" * 64, "LAB-1", RUNS)
        good = {"review": signed, "unsigned": "/u", "verdicts": {"align/verdict": "/v"}, "callsets": {}, "parameters": ReportParameters(RELEASE),
                "image": IMAGE}
        for wrong in ({"verdicts": {}}, {"verdicts": {"../verdict": "/v"}}, {"review": "reviews/S1.json"}, {"callsets": {"a/vcf": "/v"}},
                      {"image": "relative.sif"}, {"resources": {"memory": "1g"}}, {"parameters": None}):
            with self.subTest(wrong=wrong), self.assertRaises((TypeError, ValueError)):
                clinical_report(**good | wrong)
        with self.assertRaises(ValueError):
            SignedReview("reviews/S1.json", "a" * 63, "LAB-1", RUNS)
        before, after = (clinical_report(**good, resources=resources).targets["report"].spec for resources in (Resources(), Resources(memory="2g")))
        self.assertEqual(before, after)


class RecordTests(unittest.TestCase):
    """What `validate` of a signed record finds. The pipeline does this before it plans a report."""

    def problems(self, **fields):
        return review_problems({"schema_version": 1, "sample": "S1", "sample_id": "LAB-1", "runs": {}, "release": {}, "results": {}, "quality": [],
                                "candidates": [], "signatures": SIGNATURES} | fields)

    def test_two_different_people_have_to_sign(self):
        self.assertEqual(self.problems(), [])
        for second, what in (("Ada Example", "name"), ("EXAMPLE,  Ada.", "name"), ("\u00c1da Example", "name"), ("Ada\u200b Example", "name"),
                             ("Cy Other", "staff ID")):
            other = signature(second, "ae-1" if what == "staff ID" else "ZZ9")
            with self.subTest(second=second):
                self.assertEqual(self.problems(signatures=[SIGNATURES[0], other]),
                                 [f"signatures 1 and 2 have the same {what}, but two different people have to sign"])
        self.assertEqual(self.problems(signatures=SIGNATURES[:1]), ["signatures must have at least 2 entries. Two different people have to sign."])

    def test_an_unfinished_or_impossible_record_is_refused(self):
        self.assertEqual(self.problems(signatures=[SIGNATURES[0], signature("Bo Sample", "BS2", "2026-02-30")]),
                         ["signature 2 has a date that does not exist: 2026-02-30"])
        self.assertEqual(self.problems(candidates=[candidate(), candidate(decision="leave_out")]), ["candidate 2 is in the record twice"])
        self.assertTrue(self.problems(candidates=[candidate(decision="maybe")]))
        self.assertTrue(self.problems(sample_id=""))
        self.assertTrue(self.problems(approved=True))
        self.assertEqual(schema_problems([], REVIEW_SCHEMA)[0][:21], "The document must be ")


if __name__ == "__main__":
    unittest.main()
