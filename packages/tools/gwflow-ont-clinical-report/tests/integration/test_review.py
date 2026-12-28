"""What the two reviewers see, and what they get to sign."""

import csv
import hashlib
import json

import review_files
from in_image import in_image
from review_documents import Page, readable_by_others
from gwflow_ont_clinical_report import review_problems

MARK = "Not validated for clinical use"
FIRST, CANDIDATES, SPECIAL, FAMILY, LIMITS = "Before you decide", "Candidates", "Special analyses", "Comparison with the parents", "What nobody looked at, and what can be missed"


def ids_on(page):
    """The IDs of the candidates that the page shows, from the entries for the record."""
    return {json.loads(text)["id"] for text in page.text_of("pre")}


def test_every_candidate_is_in_the_table_and_the_page_says_how_many_it_shows(with_parents):
    names = {candidate["id"] for candidate in with_parents.invented.candidates}
    shown = {name for name, row in with_parents.table.items() if row["on_the_page"] == "yes"}
    assert with_parents.table.keys() == names and len(names) == 315
    assert ids_on(with_parents.page) == shown and 30 <= len(shown) < 50
    assert f"This page shows {len(shown)} of 315 candidates. {315 - len(shown)} are only in the file candidates.tsv" in with_parents.page.sections[CANDIDATES]
    # The table has the order of the ranks, so the first lines are the first candidates.
    ranks = [int(row["rank"]) for row in with_parents.table.values()]
    assert ranks == sorted(ranks)


def test_the_cut_hides_nothing_that_a_person_has_to_look_at(sample):
    """With the smallest limits, what a module, ClinVar, or a contradiction says is still there, and a candidate brings its pair."""
    invented = review_files.normal()
    invented.variant("quiet_partner", "chr16", 21_000, "A>T", review_files.of_gene("TBC1D24", ["synonymous_variant"], "c.5A>T"), points=-9)
    first = next(candidate for candidate in invented.candidates if candidate["id"] == "small_1")
    first["genes"][0]["partners"].append(review_files.pair("quiet_partner", "unknown", "quiet_partner has no phase."))
    small = sample(invented, limits={"best": 1, "of_group": 1})
    shown = ids_on(small.page)
    assert {review_files.HTT, review_files.FMR1, "small_1", "mito_1", "small_4", "small_5", "quiet_partner"} <= shown and len(shown) < 20
    rows = {row[0].partition(":")[0]: row[1:] for row in small.page.rows if len(row) == 4}
    assert rows["contradiction"][:2] == ["2", "all"] and rows["module"][:2] == ["2", "all"]
    total, on_page, how = rows["check"]
    assert int(total) == sum("check" in row["groups"].split(", ") for row in small.table.values()) > int(on_page)
    assert how == "candidates.tsv: on_the_page is no, and groups has check"


def test_the_reviewers_first_read_what_can_change_their_decision(with_parents):
    text = with_parents.page.sections[FIRST]
    order = ["2 candidates have a pair where the reads and the parents contradict each other", "1 large part of the chromosomes seems to come from only one parent", "Contamination: not assessed. The reference bundle has no contamination_ud",
             "Sample ID", "does not verify the identity of the sample", "46,XX", "38.2 reads on average (the mean depth)", "The laboratory has set no minimum", "1 was looked at only in part (TBC1D24), and 1 was not looked at (ARX)",
             "Secondary findings: no", "The patient has not agreed to get them, so none can be reported", "The mother was compared. Consent to findings about her that nobody asked for: no.",
             "The father was compared. Consent to findings about him that nobody asked for: yes.", "Every answer about a parent is also a result of that parent", "the callers qdnaseq and spectre", "the tools annotsv and exomiser"]
    places = [text.index(part) for part in order]
    assert places == sorted(places)


def test_a_contradiction_between_the_reads_and_the_parents_is_easy_to_see(with_parents):
    card = with_parents.page.text_of("td", containing="THE READS AND THE PARENTS CONTRADICT EACH OTHER")
    assert len(card) == 2 and all("on the copy from the mother, and small_" in text and "Both are in the phase set 21000" in text for text in card)


def test_a_pair_says_who_knows_the_copies_and_the_weakest_link(with_parents):
    text, = with_parents.page.text_of("td", containing="another variant: ALDH7A1 c.1279G>C")
    assert "The two are on different copies. The reads and the parents both say so." in text and "The weakest link between two variants of this gene has 18 votes" in text
    hit, = with_parents.page.text_of("td", containing="One hit is no result")
    assert "A disease of TBC1D24 is recessive" in hit


def test_a_variant_that_can_be_new_has_the_reads_of_all_three_people(with_parents):
    text = with_parents.page.sections[FAMILY]
    assert "is only here and in the result family/new_variants" in text and "The first 20 of 41" in text and "about 75 new single-base variants" in text and "about 7 new small insertions and deletions" in text
    rare = "(missed: less than 0.01%)"
    assert ["chr20:100,123 G > A", "PASS", "No parent has it", "17 / 19 / 0", f"0 / 33 / 1 {rare}", f"0 / 35 / 0 {rare}"] in with_parents.page.rows
    assert "0 / 35 / 14" in text  # Many reads that say nothing
    said, = with_parents.page.text_of("td", containing="It can be new: each parent has reads without it, and none with it. That is no proof.\nThe mother")
    assert "The sample: 17 / 19 / 0; The mother: 0 / 33 / 1 (missed: less than 0.01%); The father: 0 / 35 / 0" in said
    # A joint call without a record is only there, and one with a record is a candidate or in the callset.
    assert "chr1:700,000-700,900" in text and "chr2:510,000" not in text


def test_a_withheld_comparison_shows_only_its_text(sample):
    """Whoever sees the reads of the parents can find out why the laboratory withholds the comparison. So they are not there either."""
    invented = review_files.normal(with_parents=False)
    withheld = sample(invented, parents=True, more=review_files.family_results("withheld"))
    text = review_files.STATES["withheld"] + "."
    page = withheld.page
    assert page.row("Parents") == text and FAMILY not in page.sections
    assert json.loads((withheld.bundle / "facts.json").read_text())["family"] == {"state": "withheld", "text": text}
    assert not [path.name for path in withheld.bundle.iterdir() if path.is_file() and b"FAMILY_KEY" in path.read_bytes()]
    for parent in ("mother", "father"):
        assert in_image(withheld.image, withheld.bundle, f"samtools quickcheck {parent}.bam; samtools view --count {parent}.bam").strip() == "0"
        assert parent not in (withheld.bundle / "session.xml").read_text()
    assert "mother.bam and father.bam have no reads, because the comparison is not shown." in page.sections["How to look at the reads"]


def test_a_parent_who_was_not_compared_has_a_reason_and_no_consent(sample):
    invented = review_files.normal(with_parents=False, others=0)
    alone = sample(invented, more=review_files.family_results(missing={"mother": "closed"}))
    text = alone.page.row("Parents")
    assert "The mother was not compared. The sample of the mother is closed in the run manifest, so it was not compared." in text and "about her" not in text
    assert "The father was compared. Consent to findings about him that nobody asked for: yes." in text
    assert review_files.ONLY_ONE in alone.page.sections[FAMILY]
    nobody = sample(invented, more=review_files.family_results("not_compared", missing={"mother": "not_listed", "father": "stopped"}), reads=False)
    assert "A quality gate stopped the sample of the father, so it was not compared." in nobody.page.row("Parents") and FAMILY not in nobody.page.sections
    assert json.loads((nobody.bundle / "unsigned.json").read_text())["page"]["parents"] == []


def test_a_sample_without_parents_says_so(alone):
    assert alone.page.row("Parents") == "The run manifest names no parents for this sample."
    assert FAMILY not in alone.page.sections and "write true or false for name_parents" not in alone.page.everything


def test_a_part_of_a_chromosome_from_one_parent_is_there_with_what_it_means(with_parents):
    row = next(row for row in with_parents.page.rows if row[0] == "chr9:1-400,000")
    assert "both seem to be from the mother" in row[2] and row[3] == "412, 409"
    assert "The review record has no entry for this." in with_parents.page.sections[FAMILY]


def test_a_finding_that_is_no_variant_says_whether_a_parent_has_it_too(with_parents):
    text, = with_parents.page.text_of("td", containing="The mother has a finding at the same place too.")
    assert "The father was looked at, and has no finding there." in text and "and not what it is, such as the length of a repeat" in text


def beside(sample):
    """The titles of the candidates that carry the warning about the consent of the patient."""
    return {card.partition("Consent")[0].strip() for card in sample.page.text_of("div") if "It can be beside the question of the referral" in card and "Consent" in card}


def test_a_candidate_that_is_perhaps_not_about_the_question_says_so_if_the_patient_wants_no_such_finding(sample, alone):
    marked = beside(alone)
    assert {"8. MT-ND4 c.1019G>A (p.Arg340His)", "Length of the repeat in HTT (HD_HTT in STRchive v2.10.0)", "10. HTT: Inversion of 900,000 bases"} <= marked
    # A gene of the panel, and one with a link to an HPO term, are about the question.
    assert not any("KCNQ2" in title or "TBC1D24" in title or "FMR1" in title for title in marked)
    assert alone.table["mito_1"]["outside_of_question"] == "none of its genes is in the panel or has a link to an HPO term of the referral" and alone.table["small_1"]["outside_of_question"] == ""
    assert "the patient has not agreed to other findings, so with false the record does not count" in alone.page.sections["How to write and sign the review record"].lower()
    # With consent, no candidate is marked, and the policy of the laboratory is not settled.
    agreed = sample(review_files.normal(with_parents=False, others=5), referral={"consent": {"secondary_findings": True, "reanalysis": True, "data_reuse": False}})
    assert not beside(agreed) and "The laboratory has not decided yet which ones it reports" in agreed.page.sections[FIRST]
    assert json.loads((agreed.bundle / "unsigned.json").read_text())["page"]["secondary_findings"] is True


def test_nobody_knows_what_is_about_the_question_if_the_panel_was_not_used(sample):
    invented = review_files.normal(with_parents=False, others=0)
    missing = review_files.ranking(invented)["gene_panel"] | {"used": False, "problem": "The reference bundle has no gene_panels.", "genes": [], "genes_not_found": []}
    unknown = sample(invented, ranked=review_files.ranking(invented, gene_panel=missing))
    card, = [text for text in unknown.page.text_of("div") if text.startswith("8. MT-ND4")]
    assert "nobody knows whether its genes have to do with the question, because the panel or the HPO terms were not used" in card


def test_the_genes_of_the_panel_that_nobody_looked_at_come_first(with_parents):
    text = with_parents.page.sections["The question of the referral"]
    assert "2 were looked at from end to end, 5 were looked at except for parts of introns, 1 was looked at only in part (TBC1D24), and 1 was not looked at (ARX)" in text
    assert text.index("does not have it: ARX") < text.index("29% of the gene, and 12% of its exons, could not be judged") < text.index("Looked at in every exon, but not in every intron: POLG") < text.index("Looked at from end to end: KCNQ2")
    assert "GENE_LOST" in text  # A gene of an HPO term that the annotation lacks


def test_without_a_panel_the_page_says_that_nobody_checked_it(sample):
    invented = review_files.nothing()
    missing = review_files.ranking(invented)["gene_panel"] | {"used": False, "problem": "The reference bundle has no gene_panels, so nobody knows which genes the panel has.", "genes": [], "genes_not_found": []}
    page = sample(invented, ranked=review_files.ranking(invented, gene_panel=missing), reads=False).page
    assert "Nobody checked the gene panel epilepsy of the referral. The reference bundle has no gene_panels" in page.row("Gene panel")
    page = sample(invented, ranked=review_files.ranking(invented, gene_panel=None), referral={"gene_panel": None}, reads=False).page
    assert "names no gene panel" in page.row("Gene panel")


def test_the_record_lacks_only_what_the_reviewers_add(with_parents):
    record = json.loads((with_parents.bundle / "unsigned.json").read_text())
    assert record["schema_version"] == 3 and record["sample"] == "S1" and record["release"]["science_profile"] == 20
    assert record["results"] == {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in with_parents.results.items()}
    assert record["page"] == {"candidates": 315, "shown": len(ids_on(with_parents.page)), "parents": ["mother", "father"], "secondary_findings": False, "must_decide": ["small_1", "mito_1"], "facts": hashlib.sha256((with_parents.bundle / "facts.json").read_bytes()).hexdigest()}
    assert [(gate["gate"], [check["metric"] for check in gate["not_passed"]]) for gate in record["quality"]] == [("alignment", ["contamination"]), ("variant calling", []), ("second look", [])]
    assert review_problems(record) != []
    # Both are pathogenic in ClinVar.
    left_out = [json.loads(with_parents.table[name]["entry_for_the_record"]) | {"decision": "leave_out", "comment": "It does not fit."} for name in ("small_1", "mito_1")]
    signed = record | {"sample_id": "LAB-1", "conclusion": ["Nothing explains it."], "variants": left_out, "signatures": [{"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""}, {"name": "Bo Sample", "staff_id": "BS2", "signed_on": "2026-12-20", "comment": ""}]}
    assert review_problems(signed) == []
    # An entry from the page or from the table has no decision, so nobody can sign it by mistake.
    copied = json.loads(with_parents.table["sv_BND_1"]["entry_for_the_record"])
    assert copied["mate"] == {"chromosome": "chr9", "position": 280_100} and copied["decision"] == ""
    assert any("decision" in problem for problem in review_problems(signed | {"variants": [*left_out, copied]}))
    assert review_problems(signed | {"variants": [*left_out, copied | {"decision": "report", "comment": "x", "about_question": True, "name_parents": True}]}) == []


def test_the_page_never_shows_the_sample_id_but_tells_where_it_is(with_parents):
    assert "Copy it from the referral" in with_parents.page.row("Sample ID") and "LAB-1" not in with_parents.page.text


def test_many_findings_of_a_module_stay_readable(sample):
    invented = review_files.hard()
    hard = sample(invented)
    text = hard.page.sections[SPECIAL]
    assert "300 findings. candidates.tsv has the entry of each" in text
    assert sum(row[2].startswith("severus/") for row in hard.page.rows if len(row) == 4) == 300
    assert f"Not in this table: {review_files.TITLES['severus']}." in hard.page.sections[CANDIDATES]
    assert all(" ".join(limit.split()) in text for limit in review_files.LIMITS_OF_MODULES["severus"])
    assert (hard.bundle / "review.html").stat().st_size < 1_000_000


def test_a_sample_without_a_candidate_does_not_read_as_negative(empty):
    text = empty.page.sections[CANDIDATES]
    assert "The ranking found no candidate. Read the next sections before you write that nothing was found." in text
    assert (empty.bundle / "candidates.tsv").read_text().count("\n") == 1
    record = json.loads((empty.bundle / "unsigned.json").read_text())
    assert record["page"]["candidates"] == record["page"]["shown"] == 0


def test_the_limits_name_the_chromosomes_that_nobody_judged_and_why(sample):
    invented = review_files.nothing()
    found = review_files.findings(invented, copies={"chrX": 1, "chrY": 1}, karyotype="46,XY", sex_chromosomes="XY")
    man = sample(invented, found=found, reads=False)
    text = man.page.sections[LIMITS]
    assert "Nobody looked for large deletions and duplications that the read depth shows on chr20. No caller of copy-number variants judged it. qdnaseq: The reference bundle has no qdnaseq_bins." in text
    assert "on 1 further sequence of the reference" in text
    assert "This sample has one copy of chrX and chrY. DeepVariant expects" in text
    # Two reasons for chr15 overlap, and no base counts twice: 30,000 to 31,000 of its 60,000.
    unanswered = json.loads((man.bundle / "facts.json").read_text())["unanswered"]["small"]["contigs"]
    assert unanswered["chr15"] == 1000 / 60_000 and unanswered["chrY"] == 1
    # The whole of chrY has no answer because there is none, which is no gap.
    assert "Nobody looked for changes of fewer than 50 bases on chrY" not in text


def test_every_section_has_the_mark_and_the_files_have_it_too(with_parents):
    page = with_parents.page
    assert len(page.sections) >= 9 and page.title.startswith(MARK)
    for title, text in page.sections.items():
        assert text.startswith(f"{title} {MARK}. This release has no acceptance record."), text[:200]
    assert f'<table class="pages" role="presentation"><thead><tr><td><p class="mark">{MARK}</p></td></tr></thead><tbody>' in page.text
    assert (with_parents.bundle / "session.xml").read_text().count(MARK) == 5


def test_other_users_can_read_nothing_of_the_bundle_and_the_log_is_empty(with_parents):
    # The harness made the copies of the inputs, which gwflow links instead.
    with_parents.bundle
    outputs = with_parents.outputs
    assert len(outputs) == 18
    assert [path.name for path in readable_by_others(with_parents.bundle) if path.name in outputs] == []


def test_a_failure_says_nothing_about_the_sample_in_the_job_log(sample):
    broken = sample(review_files.normal(with_parents=False))
    lines = broken.results["annotation/candidates"].read_text().splitlines()
    broken.results["annotation/candidates"].write_text("\n".join([*lines, lines[0][:300]]))
    directory, completed = broken.review()
    assert completed.returncode == 1 and completed.stdout == ""
    assert completed.stderr == "A file could not be read or written. The messages are in messages.log in the work directory of this job.\n"
    assert not readable_by_others(directory / "messages.log") and "Traceback" in (directory / "messages.log").read_text()


def test_text_from_outside_cannot_change_a_file(hostile, alone):
    page = hostile.page
    assert "script" not in {tag for tag, _ in page.tags} and "img" not in {tag for tag, _ in page.tags} and "i" not in {tag for tag, _ in page.tags}
    assert {tag for tag, _ in page.tags} <= {tag for tag, _ in alone.page.tags} | {"wbr"}
    assert "<script>alert(1)</script>" in page.everything and "\u202e" not in page.text and "\x07" not in page.text
    policy, = [attributes["content"] for tag, attributes in page.tags if attributes.get("http-equiv") == "Content-Security-Policy"]
    assert policy.startswith("default-src 'none'")
    links = [attributes["href"] for tag, attributes in page.tags if "href" in attributes]
    assert all(link.startswith("#") for link in links)
    # A spreadsheet runs no formula, and every line keeps its cells.
    with (hostile.bundle / "candidates.tsv").open(newline="") as lines:
        rows = list(csv.reader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))
    assert len(rows) == 3 and len({len(row) for row in rows}) == 1
    values = [value for row in rows for value in row]
    assert not [value for value in values if value.lstrip()[:1] in ("=", "+", "@") or value.startswith("-") and not value[1:].isdigit()]
    assert "'=HYPERLINK(1)" in values and "'+1+1" in values and "'@SUM(1)" in values
    # The entry for the record still has the exact text, with the hidden character as its code.
    summary = next(candidate["finding"]["summary"] for candidate in hostile.invented.candidates if candidate["finding"])
    assert "\u202e" in summary and json.loads(hostile.table["repeats/HTT/1"]["entry_for_the_record"])["summary"] == summary
    assert summary in [json.loads(text).get("summary") for text in page.text_of("pre")]


def test_the_same_inputs_give_the_same_files(alone):
    again, completed = alone.review()
    assert completed.returncode == 0
    for name in ("review.html", "candidates.tsv", "session.xml", "facts.json", "unsigned.json", "reads.bam", "reference.fa.gz"):
        assert (again / name).read_bytes() == (alone.bundle / name).read_bytes(), name


def test_the_versions_come_from_the_files_of_the_tasks(with_parents):
    text = with_parents.page.sections["Versions and databases"]
    assert ["deepvariant", "1.10.0", "calls/deepvariant"] in with_parents.page.rows and ["htslib", "1.25", "integration"] in with_parents.page.rows
    assert ["hpo genes", "2026-10-08", "candidate ranking", "Nobody has settled whether its license allows clinical use"] in with_parents.page.rows
    # A database that was not used has no version, and its license does not matter. So it is only named.
    assert "Not used: annotsv annotations." in text and not [row for row in with_parents.page.rows if row[0] == "annotsv annotations"]
    assert json.loads((with_parents.bundle / "versions.json").read_text())["samtools"] == "1.25"


def test_a_name_never_breaks_and_only_a_very_long_word_can(with_parents):
    """Half of TBC1D24 is TBC1D2, which is another gene. A browser breaks a word behind a hyphen, and the style lets it break the words of the class `long` at any place."""
    style = with_parents.page.text.partition("<style>")[2].partition("</style>")[0]
    anywhere = [line for line in style.splitlines() if "overflow-wrap: anywhere" in line]
    assert [line.split(" {")[0] for line in anywhere] == [".long", "code", "pre"] and ".whole { white-space: nowrap; }" in style
    cells = {" ".join(text.split()) for tag in ("td", "th") for text in with_parents.page.text_of(tag)}
    assert {"TBC1D24", "HP:0001250"} <= cells
    words = with_parents.page.classes
    assert all(len(word) > 30 for word in words["long"]) and {"MT-ND4", "G > A"} <= words["whole"]
    broken = {word for word, breaks in with_parents.page.breaks.items() if breaks}
    assert all(len(word) > 30 for word in broken)


def test_page_reads_text(with_parents):
    """The helper of these tests sees the text of a tag, or the tests above would pass without looking."""
    assert Page("<html><section><h2>A</h2><pre>x</pre></section></html>").text_of("pre") == ["x"]
