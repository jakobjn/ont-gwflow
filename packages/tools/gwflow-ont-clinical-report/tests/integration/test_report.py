"""What the clinician reads, and which signed records get no report."""

import json
import os
import re
import shutil
from pathlib import Path

import pytest
import review_files
from gwflow_ont_clinical_report import Acceptance
from review_documents import SIGNATURES, example, readable_by_others
from review_files import FMR1, HTT

MARK = "Not validated for clinical use"
DOCUMENTED = Path(__file__).resolve().parents[2] / "docs/example"
ANSWER, FOUND, LIMITS, QUALITY, ORIGIN = "Question and answer", "What was found", "What was not looked at, and what can be missed", "Quality of the sample", "How the results were made"
UNSURE = ["sv_INV_1", "sv_BND_1", "sv_DUP_1", "depth_DEL_chr1_600000_1200000"]


def validated(key, title, claimable=True, right=350, total=350, lower_bound=0.991477, reason=None, scope=None):
    """A class of variants in an acceptance record, with a target for the sensitivity only."""
    return {"key": key, "title": title, "claimable": claimable, "precision": None, "scope": scope, "sensitivity": {
        "target": 0.99, "shown_by": "confirmed", "source": "VAL-1", "samples": 12, "right": right, "total": total, "no_call": 0, "lower_bound": lower_bound, "lower_bound_with_no_calls": lower_bound, "shown": claimable,
        "still_needed": 0 if claimable else 259, "reason": reason}}


def written(sample, *names, findings=(), comment="It fits.", name_parents=False, **options):
    """The page of a report on these candidates."""
    completed, page = sample.report([sample.entry(name, comment=comment, name_parents=name_parents) for name in names], [sample.entry(name, comment=comment, name_parents=name_parents) for name in findings], **options)
    assert completed.returncode == 0, completed.stderr + (sample.last / "messages.log").read_text()
    assert completed.stdout + completed.stderr == ""
    return page


def refused(sample, message, *names, **options):
    completed, _ = sample.report([sample.entry(name) for name in names], **options)
    assert completed.returncode == 1 and completed.stdout == "" and not (sample.last / "report.html").exists()
    assert re.search(message, completed.stderr), completed.stderr
    # The job log is open to others, so no reason names a person or a variant.
    for private in ("Ada", "Bo Sample", "LAB-1", "chr", "KCNQ2", "small_"):
        assert private not in completed.stderr


def card(page, title):
    """The text of the block of one finding."""
    text, = [text for text in page.text_of("div") if text.startswith(title)]
    return " ".join(text.split())


@pytest.fixture(scope="session")
def report(alone):
    return written(alone, "small_1", "small_2", "small_3", *UNSURE, findings=[FMR1])


def test_the_answer_of_the_reviewers_comes_first(report):
    assert list(report.sections) == [ANSWER, FOUND, LIMITS, QUALITY, ORIGIN, "Review"]
    text = report.sections[ANSWER]
    assert "LAB-1" in report.title
    order = ["Seizure (HP:0001250) and Global developmental delay", "The variant in KCNQ2 explains the seizures.", "KCNQ2 c.821C>T (p.Thr274Met), chr20:100,123", "It does not mean that there is nothing else.",
             "1 was looked at only in part (TBC1D24), and 1 was not looked at (ARX)", "has not validated how well", "does not verify the identity of the sample. A swapped sample can pass", "38.2 reads on average (the mean depth)",
             "The laboratory has set no minimum", "the callers qdnaseq and spectre", "Nobody looked for large deletions and duplications that the read depth shows on chr20 and chrM.", "contamination"]
    assert [text.index(part) for part in order] == sorted(text.index(part) for part in order)


def test_a_variant_without_a_genotype_and_a_finding_are_reported(report):
    for title, *expected in (
            ("HTT: Inversion of 900,000 bases, chr4:400,000-1,300,000", "Not known. Either no caller states how many copies have it, or the number of copies there is not clear"), ("BCR, ABL1: Junction of two places, chr22:120,500 and chr9:280,100", "BCR. It also touches ABL1."),
            ("CDKL5: Duplication of 12,000 bases, chrX:150,000-162,000", "Not sure (check): there is only one independent kind of evidence."), ("Deletion of 600,000 bases, chr1:600,000-1,200,000", "Not sure (check)"),
            ("Length of the repeat in FMR1 (FXS_FMR1 in STRchive v2.10.0), chrX:201,001-201,060", "Units of CGG in FMR1: STRdust finds 30 (benign range) and 260 (pathogenic range)", "Evidence for this disease: definitive")):
        text = card(report, title)
        assert all(part in text for part in (*expected, "It fits.")), text


def test_a_small_variant_has_its_names_its_effect_and_what_is_known(report):
    text = card(report, "KCNQ2 c.821C>T")
    for part in ("ENST_KCNQ2.1: c.821C>T p.Thr274Met", "It changes an amino acid (missense variant, exon 5 of 17)", "Some copies have it, and at least one does not (heterozygous).",
                 "PASS: at least two independent kinds of evidence show it, and nothing speaks against it.", "Autosomal dominant inheritance",
                 "Pathogenic (criteria provided, multiple submitters, no conflicts). For: Developmental and epileptic encephalopathy 7. Variation ID 21778.", "The database does not have it.",
                 "The callset has this variant a second time, as one that only a part of the cells has. It is the same variant."):
        assert part in text, part
    assert "PASS means that at least two independent kinds of evidence show the variant, and that nothing speaks against it." in report.sections[FOUND]
    assert "3 of 2,000 alleles (0.15%)" in card(report, "ALDH7A1 c.834+1G>A")


def test_a_variant_on_an_unclear_number_of_copies_is_not_called_unstated(sample):
    """The callers do state something, and only the number of chromosomes is missing."""
    invented = review_files.nothing()
    invented.variant("alone", "chr16", 31_000, "AGT>A", review_files.of_gene("TBC1D24", ["frameshift_variant"], "c.969_970del"), points=10, genotype="1/1", zygosity="no_other_allele", copies="unclear")
    invented.variant("beside", "chr16", 21_000, "A>T", review_files.of_gene("TBC1D24", ["missense_variant"], "c.5A>T"), points=2, zygosity="unknown", copies="unclear")
    unclear = sample(invented, reads=False)
    page = written(unclear, "alone", "beside")
    words = "Every call from the reads shows only the variant, and the number of copies there is not clear."
    assert words in card(page, "TBC1D24 c.969_970del")
    assert "Not known. Either no caller states how many copies have it, or the number of copies there is not clear." in card(page, "TBC1D24 c.5A>T")
    shown = card(unclear.page, "1. TBC1D24 c.969_970del")
    assert words in shown and "So it has no points for being on every copy." in shown


def test_clinvar_without_a_record_and_an_unused_clinvar_are_two_things(sample, report):
    assert "ClinVar has no record of it." in card(report, "ALDH7A1 c.834+1G>A") and "was not used" not in report.sections[FOUND]
    # ClinVar lacks variants that it describes only by their ends, so a missing record of a large one says little.
    assert "ClinVar has no record with the same sequence. It can have a large variant in another form, which nobody compared." in card(report, "HTT: Inversion")
    invented = review_files.nothing()
    invented.variant("small", "chr16", 31_000, "AGT>A", review_files.of_gene("TBC1D24", ["frameshift_variant"], "c.969_970del"), points=10)
    ranked = review_files.ranking(invented)
    ranked["databases"][0]["used"] = False
    without = sample(invented, ranked=ranked, reads=False)
    assert "ClinVar was not used." in card(written(without, "small"), "TBC1D24") and "ClinVar was not used." in card(without.page, "1. TBC1D24")


def test_two_variants_in_one_gene_say_who_knows_the_copies(report):
    text = card(report, "ALDH7A1 c.834+1G>A")
    assert "ALDH7A1 also has another variant: ALDH7A1 c.1279G>C (p.Glu427Gln), chr5:50,200. The two are on different copies. The reads say so, and nothing else confirms it." in text
    assert "The weakest link between two variants of this gene has 18 votes" in text


def test_one_hit_in_a_recessive_gene_is_no_result(alone):
    text = card(written(alone, "small_6"), "TBC1D24")
    assert "need a change of both copies, and only this one was found. That is a reason to look further, and no result. Not every part of the gene could be judged" in text


def test_a_second_reported_variant_in_the_gene_is_named_also_if_the_ranking_did_not_compare_it(sample):
    """The ranking leaves a frequent one out, and does not know what a reviewer adds by hand."""
    invented = review_files.nothing()
    invented.variant("first", "chr16", 31_000, "AGT>A", review_files.of_gene("TBC1D24", ["frameshift_variant"], "c.969_970del", one_hit="A disease of TBC1D24 is recessive.", left_out=["frequent"]), points=10)
    invented.variant("frequent", "chr16", 21_000, "A>T", review_files.of_gene("TBC1D24", ["missense_variant"], "c.5A>T", left_out=["first"]), points=2)
    invented.variant("by_hand", "chr16", 22_000, "A>T", candidate=False, GENE="TBC1D24,OTHER")
    of_two = sample(invented, reads=False)
    by_hand = {"id": "by_hand", "chromosome": "chr16", "position": 22_000, "end": 22_000, "mate": None, "type": None, "duplicated": None, "length": 1, "reference": "A", "alternative": "T", "decision": "report",
               "comment": "It fits.", "about_question": True, "name_parents": None}
    for others, titles in (([of_two.entry("frequent")], ["TBC1D24 c.5A>T, chr16:21,000"]), ([by_hand], ["A > T, chr16:22,000"]), ([of_two.entry("frequent"), by_hand], ["TBC1D24 c.5A>T, chr16:21,000", "A > T, chr16:22,000"])):
        completed, page = of_two.report([of_two.entry("first"), *others])
        assert completed.returncode == 0, completed.stderr
        text = card(page, "TBC1D24 c.969_970del")
        assert "only this one was found" not in text
        for title in titles:
            assert f"TBC1D24 also has {title}, which is in this report too. Nobody compared the two, so nobody knows whether they are on the same copy." in text
            assert "TBC1D24 also has TBC1D24 c.969_970del, chr16:31,000-31,002, which is in this report too." in card(page, title.partition(",")[0])
    # What the reviewers left out stays out, also here.
    completed, page = of_two.report([of_two.entry("first"), of_two.entry("frequent", "leave_out", "It is frequent.")])
    assert completed.returncode == 0 and "only this one was found" in card(page, "TBC1D24 c.969_970del") and "c.5A>T" not in page.text


def test_nothing_that_the_reviewers_left_out_is_in_the_report(alone):
    entries = [alone.entry("small_2"), alone.entry("small_3", "leave_out", "A SECRET comment"), alone.entry("mito_1", "leave_out", "A SECRET comment")]
    completed, page = alone.report(entries, [alone.entry(FMR1, "leave_out", "A SECRET comment")])
    assert completed.returncode == 0
    for hidden in ("SECRET", "c.1279G>C", "MT-ND4", "Units of CGG", "small_3"):
        assert hidden not in page.text, hidden
    assert "The reviewers can have seen things that they do not report here." in page.sections[ANSWER]
    # The same sentence is there if they left out nothing, so it tells nothing about this sample.
    assert "The reviewers can have seen things that they do not report here." in written(alone, "small_2").sections[ANSWER]


def test_the_report_names_a_parent_only_if_the_reviewers_say_so(with_parents):
    silent = written(with_parents, "small_1", "small_2", "small_3", name_parents=False)
    for title in ("KCNQ2", "ALDH7A1 c.834+1G>A", "ALDH7A1 c.1279G>C"):
        assert not [word for word in ("mother", "father", "parent") if word in card(silent, title).lower()], title
    assert "The two are on different copies. The reads say so." in card(silent, "ALDH7A1 c.834+1G>A")
    open_ = written(with_parents, "small_1", "small_2", "small_3", name_parents=True)
    text = card(open_, "KCNQ2")
    assert "It can be new: each parent has reads without it, and none with it. That is no proof." in text
    assert "The reads and the parents both say so." in card(open_, "ALDH7A1 c.834+1G>A")


PARENT_WORDS = "mother", "father", "contradict"


def test_what_the_parents_say_about_a_pair_needs_the_word_of_the_reviewers_for_both_variants(with_parents):
    """A pair is about two variants. One entry must not tell what the reviewers held back at the other one."""
    entries = [with_parents.entry("small_2", name_parents=True), with_parents.entry("small_3", name_parents=False), with_parents.entry("small_4", name_parents=True), with_parents.entry("small_5", name_parents=False)]
    completed, page = with_parents.report(entries)
    assert completed.returncode == 0
    pairs = [row[1] for row in page.rows if row[0] == "Second variant in the gene"]
    assert len(pairs) == 4 and not [word for text in pairs for word in PARENT_WORDS if word in text.lower()]
    # The entry with permission still says what the parents have of its own variant, and the other one says nothing.
    assert "The mother has it on some copies." in card(page, "ALDH7A1 c.834+1G>A") and "mother" not in card(page, "ALDH7A1 c.1279G>C").lower()
    # Where the parents contradict the reads, the reads alone must not look settled, and nothing may hint at the reason.
    text = card(page, "POLG c.1399G>A")
    assert "The reads alone do not settle whether the two are on the same copy or on different ones. Ask the laboratory if it matters." in text


def test_the_limits_of_the_comparison_are_there_once_and_without_what_only_reviewers_need(with_parents):
    page = written(with_parents, "small_1", "small_2", name_parents=True)
    text = page.sections[FOUND]
    assert "The sample was compared with both parents. Where an entry says nothing about the parents, ask the laboratory." in text
    kept = [limit for limit in review_files.LIMITS_OF_FAMILY if limit in text]
    assert len(kept) == 4 and all(page.everything.count(limit) == 1 for limit in kept) and "germ cells alone" in " ".join(kept)
    for hidden in ("COPY", "beside each candidate", "Whatever a report says about a parent"):
        assert hidden not in page.everything
    # Without a word about a parent, their limits would only raise questions. The sentence that a missing word means nothing stays.
    silent = written(with_parents, "small_1", "small_2").sections[FOUND]
    assert "Where an entry says nothing about the parents, ask the laboratory." in silent and "germ cells" not in silent


def test_a_finding_names_a_parent_only_if_the_reviewers_say_so(with_parents):
    assert "The mother has a finding at the same place too. The father was looked at, and has no finding there." in card(written(with_parents, findings=[FMR1], name_parents=True), "Length of the repeat in FMR1")
    assert "mother" not in card(written(with_parents, findings=[FMR1]), "Length of the repeat in FMR1")


def test_why_a_parent_was_not_compared_is_not_for_the_clinician(sample):
    """The reason can be about the parent, such as a sample that a gate stopped. A withheld comparison has a text that the laboratory wrote for everyone."""
    invented = review_files.normal(with_parents=False, others=0)
    ranked = review_files.ranking(invented)
    ranked["not_used"].append({"what": "parents", "name": None, "text": "SECRET reason about the father."})
    given = sample(invented, ranked=ranked, more=review_files.family_results("withheld"))
    page = written(given, "small_1")
    assert "SECRET" not in page.text and "FAMILY_KEY" not in page.text
    assert page.sections[LIMITS].count(f"{review_files.STATES['withheld']}.") == 1 and not [word for word in ("mother", "father") if word in page.everything]


def test_a_finding_beside_the_question_needs_the_consent_of_the_patient(sample, alone):
    """The record is checked before the report is planned. The job refuses it again, because nobody may go around this."""
    beside = [alone.entry("small_1"), alone.entry("mito_1", about_question=False)]
    completed, _ = alone.report(beside)
    assert completed.returncode == 1 and not (alone.last / "report.html").exists()
    # The job log is open to others, so it does not say what the patient agreed to.
    assert completed.stderr == "The review record reports something that the run manifest does not allow.\n"
    # What is left out is not reported, so it needs no consent.
    completed, page = alone.report([beside[0], beside[1] | {"decision": "leave_out"}])
    assert completed.returncode == 0 and "MT-ND4" not in page.text
    agreed = sample(review_files.normal(with_parents=False, others=0), referral={"consent": {"secondary_findings": True, "reanalysis": True, "data_reuse": False}})
    completed, page = agreed.report(beside)
    assert completed.returncode == 0
    assert "No. It was found beside the question of the referral, and the patient has agreed to get such findings." in card(page, "MT-ND4") and "About the question" not in card(page, "KCNQ2")


# The number of chromosomes: the karyotype, the copies of some chromosomes, the sex chromosomes, and the reason if it is not clear
UNUSUAL = {
    "one more chrX": ("47,XXY", {"chrX": 2, "chrY": 1}, "XXY", None), "one more chr22": ("47,XX,+22", {"chr22": 3}, "XX", None), "one chrX less": ("45,X", {"chrX": 1}, "X", None),
    "in a part of the cells": ("not_confident", {"chrX": None, "chrY": None}, "not_confident", "chrX has 1.6 copies, which is not near a whole number. The copies in its bins: median 1.6."),
}


def with_chromosomes(sample, karyotype="46,XX", copies=None, sexes="XX", reason=None, unusual=(), **options):
    """A sample without a candidate, and what the documents say about its chromosomes. `unusual` has those that a module could not judge because of their number."""
    invented = review_files.nothing()
    for name in unusual:
        invented.modules["homozygosity"]["loci"][name] |= {"state": "not_assessed", "findings": None, "regions": [{"chromosome": name, "start": 0, "end": 1000}], "not_assessed": {
            "cause": "gate_failed", "reason": f"The sample has 3 copies of {name}, and this module can only compare two."}}
    found = review_files.findings(invented, copies=copies, karyotype=karyotype, sex_chromosomes=sexes)
    judged = review_files.verdicts(contamination=review_files.NO_PANEL_OF_PEOPLE, karyotype=(None, reason) if reason else karyotype)
    judged["align/verdict"]["information"] += [{"metric": f"{name.lower()}_copies", "value": f"median {number}, 5% quantile {number}, 95% quantile {number}", "reason": None} for name, number in (copies or {}).items()]
    return sample(invented, found=found, judged=judged, reads=False, **options)


@pytest.fixture(scope="session")
def usual(sample):
    return with_chromosomes(sample)


@pytest.mark.parametrize("case", UNUSUAL)
def test_an_unusual_number_of_chromosomes_is_in_the_report_only_if_the_reviewers_report_it(sample, usual, case):
    """The patient can have refused such findings, so a report without it must not even hint at it."""
    karyotype, copies, sexes, reason = UNUSUAL[case]
    unusual = with_chromosomes(sample, karyotype, copies, sexes, reason)
    said = reason or karyotype
    summary = unusual.entry("karyotype")["summary"]
    assert said in summary
    entry, = [text for text in unusual.page.text_of("div") if text.startswith("Number of chromosomes")]
    assert summary in entry and "The patient has not agreed to such findings, so it can only be reported if it is about the question." in entry
    # Without a decision, there is no report, and the job log does not say what is missing.
    completed, _ = unusual.report(decide=False)
    assert completed.returncode == 1 and completed.stderr == "The review record lacks 1 decision. The review page lists what needs one.\n"
    completed, _ = unusual.report((), [unusual.entry("karyotype", about_question=False)])
    assert completed.returncode == 1 and completed.stderr == "The review record reports something that the run manifest does not allow.\n"
    # Left out, every word is the same as for a sample with a usual number.
    completed, page = unusual.report((), [unusual.entry("karyotype", "leave_out", "It is not about the question.")])
    assert completed.returncode == 0, completed.stderr
    _, expected = usual.report()
    for section in (ANSWER, FOUND, LIMITS, QUALITY, ORIGIN):
        assert page.sections[section] == expected.sections[section]
    completed, page = unusual.report((), [unusual.entry("karyotype", comment="It fits.")])
    assert completed.returncode == 0, completed.stderr
    text = card(page, "Number of chromosomes")
    assert summary in text and "It fits." in text and "Confirm with another method" in text and "Number of chromosomes" in page.sections[ANSWER]


def test_a_place_that_was_not_judged_because_of_the_number_of_chromosomes_does_not_tell_the_number(sample):
    """The report has to name the place, because nobody looked at it. The reason would tell the rest."""
    unusual = with_chromosomes(sample, "47,XX,+22", {"chr22": 3}, unusual=["chr22"])
    completed, page = unusual.report((), [unusual.entry("karyotype", "leave_out", "It is not about the question.")])
    assert completed.returncode == 0
    text = page.sections[LIMITS]
    assert "Long stretches of chr22 in which both copies are the same" in text and "Ask the laboratory for the reason." in text and "3 copies" not in page.text
    completed, page = unusual.report((), [unusual.entry("karyotype")])
    assert "The sample has 3 copies of chr22, and this module can only compare two." in page.sections[LIMITS]


def test_what_clinvar_calls_pathogenic_needs_a_decision(alone):
    """Otherwise the reviewers can miss it, and nobody notices."""
    text, = [text for text in alone.page.text_of("ul") if "KCNQ2 c.821C>T" in text and "MT-ND4" in text and "TBC1D24" not in text]
    completed, _ = alone.report([alone.entry("small_1")], decide=False)
    assert completed.returncode == 1 and completed.stderr == "The review record lacks 1 decision. The review page lists what needs one.\n"
    completed, _ = alone.report([alone.entry("small_1", "leave_out", " "), alone.entry("mito_1", "leave_out", "")], decide=False)
    assert completed.returncode == 1 and "lacks 2 decisions" in completed.stderr
    completed, page = alone.report([alone.entry("small_1"), alone.entry("mito_1", "leave_out", "It is not about the question.")], decide=False)
    assert completed.returncode == 0 and "MT-ND4" not in page.text


def test_the_reasons_to_confirm_are_said_once(alone):
    page = written(alone, "small_1", "small_3", findings=[FMR1])
    text = page.sections[FOUND]
    assert text.count("Another method has to confirm everything here before anyone acts on it.") == 1 and not [row for row in page.rows if row[0] == "Confirm with another method"]


def test_the_documentation_shows_what_the_tasks_write_and_breaks_no_consent(with_parents):
    signed = example(with_parents)
    completed, page = with_parents.report(signed["variants"], signed["findings"], record=signed["record"])
    assert completed.returncode == 0, completed.stderr
    # The patient agreed to nothing beside the question, and the mother to no finding about her.
    assert "HTT" not in page.sections[FOUND] and "MT-ND4" not in page.text
    named = [card(page, item) for item in ("KCNQ2", "ALDH7A1 c.834", "ALDH7A1 c.1279", "CDKL5", "Length of the repeat in FMR1")]
    assert [text.count("mother") for text in named[1:]] == [0, 0, 0, 0] and "The mother was looked at, and does not have it." in named[0]
    for name, path in ("review.html", with_parents.bundle / "review.html"), ("report.html", with_parents.last / "report.html"), ("signed-review.json", with_parents.last / "signed.json"):
        if os.environ.get("WRITE_EXAMPLE"):
            shutil.copyfile(path, DOCUMENTED / name)
        assert (DOCUMENTED / name).read_bytes() == path.read_bytes(), f"docs/example/{name} is not what the Tasks write. If the change is on purpose, look at the document, and run this test again with WRITE_EXAMPLE=1"


def test_without_a_reported_finding_the_report_does_not_read_as_negative(empty):
    page = written(empty, record={"conclusion": ["No variant explains the seizures."]})
    text = page.sections[ANSWER]
    assert "The two reviewers report no variant and no other finding." in text and "It does not mean that there is nothing." in text
    assert text.index("It does not mean that there is nothing.") < text.index("1 was looked at only in part (TBC1D24), and 1 was not looked at (ARX)")


def test_without_a_panel_in_the_bundle_the_first_page_says_that_nobody_checked_it(sample):
    invented = review_files.nothing()
    missing = {"name": "epilepsy", "used": False, "problem": "The reference bundle has no gene_panels, so nobody knows which genes the panel has.", "genes": [], "genes_not_found": []}
    page = written(sample(invented, ranked=review_files.ranking(invented, gene_panel=missing), reads=False))
    assert "Nobody checked the gene panel epilepsy of the referral. The reference bundle has no gene_panels" in page.sections[ANSWER]


def test_the_limits_say_what_was_not_looked_at_and_why(report):
    text = report.sections[LIMITS]
    for part in ("Not looked at at all, because the annotation of the genome does not have it: ARX.", "29% of the gene, and 12% of its exons, could not be judged for changes of fewer than 50 bases",
                 "Nobody looked for large deletions and duplications that the read depth shows on chr20. No caller of copy-number variants judged it. qdnaseq: The reference bundle has no qdnaseq_bins. spectre: Spectre is switched off",
                 f"The special analysis “{review_files.TITLES['locityper']}” did not run. The reference bundle has no locityper_loci.", "The tool “exomiser” (what a variant can do) did not run. The science profile switches it off.",
                 "SMN1 and SMN2 (spinal muscular atrophy)", "The genes there are SMN1, SMN2, SERF1A", "The check of contamination was not assessed.", "This report cannot say whether a variant is new or inherited, because it has no comparison with the parents."):
        assert part in text, part
    copies, = [row for row in report.rows if row[0] == "Large deletions and duplications that only the read depth shows"]
    assert 90 < float(copies[1].removesuffix("% of the genome")) < 95 and copies[2] == "No"
    assert [review_files.TITLES["repeats"], "Done for FMR1, HTT, ATN1."] in report.rows


def test_the_warning_about_a_single_chromosome_does_not_tell_whether_the_sample_has_one(sample):
    texts = set()
    for copies in ({"chrX": 1, "chrY": 1}, {"chrX": 1}, {"chrX": None, "chrY": None}, {}):
        invented = review_files.nothing()
        text = written(sample(invented, found=review_files.findings(invented, copies=copies), reads=False)).sections[LIMITS]
        start = text.index("Where a sample has only one copy of a chromosome")
        texts.add(text[start:text.index(".", text.index("can miss a variant there that only some of the reads have", start))])
    assert len(texts) == 1


def test_without_an_acceptance_record_every_part_has_the_mark_and_says_once_that_nothing_is_validated(alone, report):
    page = written(alone, "small_1", "sv_INV_1", not_accepted="The acceptance record is for release 1.1.0.")
    for title, text in page.sections.items():
        assert text.startswith(f"{title} {MARK}. The acceptance record is for release 1.1.0."), text[:200]
    assert page.title.startswith(MARK)
    # Browsers print the head of this table again on every page.
    assert f'<table class="pages" role="presentation"><thead><tr><td><p class="mark">{MARK}</p></td></tr></thead><tbody>' in page.text
    assert report.sections[FOUND].count("has not validated this pipeline for any kind of result") == 1 and "Not validated:" not in card(report, "KCNQ2")


def test_each_reported_variant_has_its_class(alone):
    acceptance = Acceptance("ACC-7", "2027-03-01", [validated("snv", "Single bases"), validated("inversion", "Inversions"), validated("deletion", "Large deletions", claimable=False, right=40, total=40, lower_bound=0.927842, reason="Too few known variants.")])
    page = written(alone, "small_1", "small_6", "sv_INV_1", "sv_DEL_1", findings=[FMR1], acceptance=acceptance)
    assert "The laboratory validated this kind: Single bases." in card(page, "KCNQ2")
    assert "Not validated: the laboratory has not shown how well it finds this kind (small insertions and deletions" in card(page, "TBC1D24")
    # The class was validated, but the validation counted only calls that are sure.
    assert "Outside of the validation: this kind was validated (Inversions), but a call that is not sure does not count as validated." in card(page, "HTT: Inversion")
    assert "Not validated: " in card(page, "NRXN1") and "Not validated: " in card(page, "Length of the repeat in FMR1")
    assert "The laboratory validated this release for: Single bases; Inversions." in page.sections[ANSWER]
    rows = {row[0]: row[2] for row in page.rows if len(row) == 3}
    assert rows["Single bases"] == "Yes. Found: At least 99.14% (target 99%), 350 of 350 in 12 people" and rows["Large deletions"] == "At least 92.78% (target 99%), 40 of 40 in 12 people" or rows["Large deletions"].startswith("No")
    # A class that the criteria do not have stands out.
    assert rows["Duplications"] == "No. The acceptance record does not have this kind."
    # Every part keeps the mark for the class without enough evidence.
    assert all(text.startswith(f"{title} {MARK}: Large deletions. The acceptance record covers only other classes.") for title, text in page.sections.items())


AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
CAMPAIGN = {"sha256": "c" * 64, "genome": "HG003", "depth": 30.0, "seed": 1, "pipeline": "1.0.0", "runs": [{"run_id": "run-7", "basecall_model": "sup@v5.2.0", "modified_base_model": "5mC@v2"}]}


def scope(type, shortest=None, longest=None, chromosomes=AUTOSOMES, stratum="easy"):
    """What the scores behind a claim cover."""
    return {"genome": "HG003", "callset": "HG003.A3.resolve_pass", "scorer": "hap.py", "truth": "v4.2.1", "chromosomes": chromosomes, "stratum": stratum, "type": type, "shortest": shortest,
            "longest": longest, "campaign_sha256": CAMPAIGN["sha256"], "limitations": ["Half of its variants are in HG002 too."]}


def accepted_for(*classes):
    return Acceptance("ACC-7", "2027-03-01", classes, [CAMPAIGN])


def test_a_claim_names_what_was_measured(alone):
    """A claim for easy regions would otherwise look like one for the whole genome."""
    page = written(alone, "small_1", acceptance=accepted_for(validated("snv", "Single bases", scope=scope("SNP")), validated("deletion", "Deletions", scope=scope("DEL", 50, stratum="all"))))
    where = "on chr1 to chr22, in the regions of easy where the truth of HG003 is certain"
    assert f"The laboratory validated this kind: Single bases. It was measured only {where}, at a depth of 30. Nobody checked whether this variant is in such a region." in card(page, "KCNQ2")
    assert "The laboratory validated this release for: Single bases (chr1 to chr22 only); Deletions (from 50 bases, chr1 to chr22 only)." in page.sections[ANSWER]
    rows = {row[0]: row for row in page.rows if len(row) == 4}
    assert rows["Single bases"][3] == f"Only {where}" and rows["Deletions"][3] == "Only deletions from 50 bases, on chr1 to chr22, in the regions where the truth of HG003 is certain"
    assert ["HG003", "30", "run-7", "sup@v5.2.0", "5mC@v2"] in page.rows and "HG003: Half of its variants are in HG002 too." in page.sections[ORIGIN]
    assert MARK not in page.text


@pytest.mark.parametrize("name, title, entry, reason", [
    ("small_1", "KCNQ2", ("snv", "Single bases", scope("SNP", chromosomes=["chr1", "chr2", "chr3", "chr5"])), "only on chr1 to chr3 and chr5, and this variant is on chr20"),
    ("small_6", "TBC1D24", ("indel", "Small changes", scope("INDEL", 10, 49)), "only with lengths from 10 to 49 bases, and this variant has 1"),
    ("sv_DEL_1", "NRXN1", ("deletion", "Deletions", scope("DEL", 50, 99)), "only with lengths from 50 to 99 bases, and this variant has "),
    ("sv_DEL_1", "NRXN1", ("deletion", "Deletions", scope("DUP", 50)), "only for duplications, and this variant is a deletion"),
], ids=["another chromosome", "a shorter one", "a longer one", "another type"])
def test_a_variant_outside_of_what_was_measured_is_not_validated(alone, name, title, entry, reason):
    page = written(alone, name, acceptance=accepted_for(validated(entry[0], entry[1], scope=entry[2])))
    assert f"Not validated: the laboratory measured this kind ({entry[1]}) {reason}" in card(page, title) and "The laboratory validated this kind" not in card(page, title)
    # Each printed page has the mark, although the class itself is accepted.
    mark = f"{MARK}: 1 variant in this report"
    assert all(text.startswith(f"{heading} {mark}. ") for heading, text in page.sections.items()) and f'<p class="mark">{mark}</p>' in page.text


def test_an_accepted_release_has_no_mark(alone):
    page = written(alone, "small_1", acceptance=Acceptance("ACC-7", "2027-03-01", [validated("snv", "Single bases")]))
    assert MARK not in page.text and page.row("Acceptance record") == "ACC-7, 2027-03-01"


def test_every_flag_has_its_reason_and_the_provisional_settings_are_listed(alone):
    page = written(alone, provisional={"align": {"preset": "lr:hq"}, "phase": {"tiers": ["PASS", "check"]}})
    missing = "The reference bundle has no contamination_ud, contamination_mu, contamination_bed."
    assert ["Not assessed", "contamination", "Not measured", "flag above 0.01; stop above 0.02 (not validated)", missing, "Supply what the check needs, or replace it with another check before the results are used."] in page.rows
    text = page.sections[QUALITY]
    assert text.index("The sample is flagged") < text.index("Checks after the variant calling") < text.index("Every check here passed.") and "These checks use provisional limits, which have not been validated: read N50, contamination" in text
    assert ["align", "preset", "lr:hq"] in page.rows and ["phase", "tiers", "PASS, check"] in page.rows
    assert ["hpo genes", "2026-10-08", "candidate ranking", "Nobody has settled whether its license allows clinical use"] in page.rows
    assert ["deepvariant", "1.10.0", "calls/deepvariant"] in page.rows


def test_it_names_the_release_the_runs_and_the_reviewers(report):
    for text in ("1.2.0", "GRCh38_test", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2"):
        assert text in report.sections[ORIGIN]
    assert ["Bo Sample", "BS2", "2026-12-21", "Compared with the referral."] in report.rows
    # The date is that of the last signature, and not the day on which the job ran.
    assert "Signed on 2026-12-21." in re.sub("<[^>]+>", "", report.text)


def test_a_record_that_differs_from_the_results_is_refused(alone):
    for field, value in (("end", 1), ("length", 7), ("position", 400_001), ("alternative", "<DUP>"), ("mate", {"chromosome": "chr9", "position": 1})):
        wrong = alone.entry("sv_INV_1") | {field: value}
        completed, _ = alone.report([alone.entry("small_1"), wrong])
        assert completed.returncode == 1 and ("Variant 2 of the review record differs from the callset in" in completed.stderr or "Variant 2 of the review record is not in the callset" in completed.stderr), completed.stderr
        assert "chr" not in completed.stderr
    # The decision to leave something out counts for the same variant only, too.
    completed, _ = alone.report([alone.entry("sv_INV_1", "leave_out") | {"length": 1}])
    assert "Variant 1 of the review record differs from the callset in length" in completed.stderr
    completed, _ = alone.report((), [alone.entry(FMR1) | {"summary": "The longer copy has 17 repeats."}])
    assert "Finding 1 of the review record has another summary than the results" in completed.stderr
    completed, _ = alone.report((), [alone.entry(FMR1) | {"id": "repeats/FXS_FMR1/9"}])
    assert "Finding 1 of the review record is not a finding of this sample" in completed.stderr


def test_a_variant_that_is_no_candidate_can_be_reported(alone):
    entry = {"id": "quiet_1", "chromosome": "chr9", "position": 5000, "end": 5000, "mate": None, "type": None, "duplicated": None, "length": 1, "reference": "A", "alternative": "G", "decision": "report", "comment": "It fits.", "about_question": True, "name_parents": None}
    completed, page = alone.report([entry])
    assert completed.returncode == 0 and "It fits." in card(page, "A > G, chr9:5,000")


def test_an_insertion_that_is_a_second_copy_reads_as_a_duplication_on_the_page_and_in_the_report(sample):
    """The callset keeps the insertion, so the entry for the record has its place and its bases, and also what is there twice."""
    invented = review_files.nothing()
    invented.variant("sv_copy", "chr20", 100_500, "INS:6000", review_files.of_gene("KCNQ2", ["coding_sequence_variant"]), points=5, DUPLICATED="98001,104000")
    invented.variant("sv_new", "chr20", 110_000, "INS:300", review_files.of_gene("KCNQ2"), points=4)
    copied = sample(invented)
    row = copied.table["sv_copy"]
    assert (row["change"], row["place_for_igv"]) == ("Duplication of 6,000 bases", "chr20:98001-104000") and copied.table["sv_new"]["change"] == "Insertion of 300 bases"
    entry = copied.entry("sv_copy", comment="It fits.", name_parents=None)
    assert (entry["type"], entry["position"], entry["duplicated"]) == ("INS", 100_500, [98_001, 104_000])
    title = "KCNQ2: Duplication of 6,000 bases"
    assert "chr20:98,000-104,000. Duplication of 6,000 bases. In the callset and in the reads it is an insertion behind chr20:100,500." in card(copied.page, f"1. {title}")
    completed, page = copied.report([entry])
    assert completed.returncode == 0, completed.stderr
    assert "chr20:98,000-104,000. Duplication of 6,000 bases." in card(page, title)
    completed, _ = copied.report([entry | {"duplicated": None}])
    assert "Variant 1 of the review record differs from the callset in duplicated" in completed.stderr


def test_a_record_without_an_answer_or_without_two_people_makes_no_report(alone):
    """Whoever plans the report checks the record against its schema first. The job looks for the two most important parts again."""
    for change in {"conclusion": []}, {"signatures": SIGNATURES[:1]}, {"signatures": [SIGNATURES[0], SIGNATURES[1] | {"staff_id": SIGNATURES[0]["staff_id"]}]}:
        refused(alone, "needs a conclusion, and the signatures of two people", record=change)


def test_results_that_changed_after_the_signatures_are_not_reported(alone):
    def changed(path, text):
        return lambda directory: (directory / path).write_text(text)

    refused(alone, "not the ones that were reviewed: align/verdict. Review the sample again", change=changed("results/align/verdict", json.dumps(review_files.alignment_verdict(mean_depth=12.0))))
    refused(alone, "facts.json is not the one that the reviewers saw", change=changed("facts.json", "{}"))
    refused(alone, "The review record changed after this report was planned", change=lambda directory: (directory / "signed.json").write_text("{}"))
    refused(alone, "signed for another sample, other sequencing runs, or another release", record={"runs": {"R1": "c" * 64}})
    refused(alone, "`quality` of the review record is not what the pipeline wrote", record={"quality": []})
    refused(alone, "`page` of the review record is not what the pipeline wrote", record={"page": {"candidates": 0, "shown": 0, "parents": [], "secondary_findings": True, "facts": "a" * 64}})


@pytest.mark.parametrize("judged", [{"read_n50": 1000}, {"contamination": 0.4}])
def test_a_stopped_sample_gets_no_report(sample, judged):
    refused(sample(review_files.nothing(), judged=review_files.verdicts(**judged), reads=False), "A quality gate stopped this sample")


def test_text_from_outside_cannot_change_the_report(hostile, report):
    nasty = "</p></td><script>alert(1)</script>\u202e<style>*{display:none}</style>"
    signatures = [signature | {"name": nasty, "comment": nasty} for signature in SIGNATURES]
    completed, page = hostile.report([hostile.entry("=HYPERLINK(1)", comment=nasty)], [hostile.entry("repeats/HTT/1", comment=nasty)], record={"conclusion": [nasty], "signatures": signatures})
    assert completed.returncode == 0, (hostile.last / "messages.log").read_text()
    assert {tag for tag, _ in page.tags} <= {tag for tag, _ in report.tags} | {"wbr"}
    assert page.text.count("<style>") == 1 and "\u202e" not in page.text and "\x07" not in page.text
    assert page.sections[ANSWER].count("<script>alert(1)</script>") >= 1 and list(page.sections) == list(report.sections)


def test_it_needs_no_network_and_runs_nothing(report):
    assert not {"script", "img", "link", "iframe", "form"} & {tag for tag, _ in report.tags}
    assert not [attributes for _, attributes in report.tags if {"src", "onclick", "onload"} & attributes.keys()]
    assert "http" not in report.text.replace("http-equiv", "") and "default-src 'none'" in report.text


def test_the_same_inputs_give_the_same_bytes_and_others_cannot_read_them(alone):
    assert written(alone, "small_1").text == written(alone, "small_1").text
    assert [path.name for path in readable_by_others(alone.last) if path.name in ("report.html", "versions.json", "messages.log", "signed.bed")] == []
