"""Score the example's callset with the real hap.py and vcfdist, and compare the counts with those that were worked out by hand for each case."""

import csv
import gzip
import json
import runpy
from pathlib import Path

import pytest
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import SCORES_SCHEMA
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_callsets.py")
CASES, snp = MADE["CASES"], MADE["snp"]

# For hap.py, a variant counts once and needs the right genotype: truth_tp, truth_fn, calls_tp, calls_fp, wrong_genotype, outside_confident.
HAPPY = "truth_tp", "truth_fn", "calls_tp", "calls_fp", "wrong_genotype", "outside_confident"
FOUND, MISSED, FALSE, WRONG_GENOTYPE = (1, 0, 1, 0, 0, 0), (0, 1, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0), (0, 1, 0, 1, 1, 0)
# For vcfdist, each copy counts: truth_tp, truth_fn, calls_tp, calls_fp, phase_dependent_fn, phase_dependent_fp.
VCFDIST = "truth_tp", "truth_fn", "calls_tp", "calls_fp", "phase_dependent_fn", "phase_dependent_fp"
ONE, NOTHING = (1, 0, 1, 0, 0, 0), (0, 0, 0, 0, 0, 0)

EXPECTED = {
    # Case: the type of its variants, what it adds for hap.py, and what it adds for vcfdist.
    "the same variant": ("SNP", FOUND, ONE),
    "a different representation": ("INDEL", FOUND, ONE),
    "one copy called as two": ("SNP", WRONG_GENOTYPE, (1, 0, 1, 1, 0, 0)),
    "two copies called as one": ("SNP", WRONG_GENOTYPE, (1, 1, 1, 0, 0, 0)),
    "missed": ("SNP", MISSED, (0, 1, 0, 0, 0, 0)),
    "false": ("SNP", FALSE, (0, 0, 0, 1, 0, 0)),
    "false outside the confident regions": ("SNP", (0, 0, 0, 0, 0, 1), NOTHING),
    "the last base of the stratum": ("SNP", FOUND, ONE),
    "the first base after the stratum": ("SNP", FOUND, ONE),
    "RefCall": ("SNP", MISSED, (0, 1, 0, 0, 0, 0)),
    "not PASS": ("SNP", MISSED, (0, 1, 0, 0, 0, 0)),
    "half missing": ("SNP", FOUND, ONE),
    "haploid chrX": ("SNP", FOUND, (2, 0, 2, 0, 0, 0)),
    "haploid chrX, called as two equal copies": ("SNP", FOUND, (2, 0, 2, 0, 0, 0)),
    "haploid chrX, called as heterozygous": ("SNP", WRONG_GENOTYPE, (1, 1, 1, 0, 0, 0)),
    "false on chrY, where the truth has no variant": ("SNP", FALSE, (0, 0, 0, 2, 0, 0)),
    "a variant under a deletion": ({"SNP": 1, "INDEL": 1}, FOUND, ONE),
    "two different alleles": ("SNP", FOUND, (2, 0, 2, 0, 0, 0)),
    "two different alleles in two records, as in a merged callset": ("INDEL", FOUND, (2, 0, 2, 0, 0, 0)),
    "one of two different alleles": ("SNP", WRONG_GENOTYPE, (1, 1, 1, 0, 0, 0)),
    "close variants on two copies, called without a phase": ({"SNP": 2}, FOUND, (.5, .5, .5, .5, .5, .5)),
    "close variants on two copies, called on one": ({"SNP": 2}, FOUND, (.5, .5, .5, .5, 0, 0)),
    "an insertion of 49 bases": ("INDEL", FOUND, ONE),
    "an insertion of 50 bases, missed": ("INDEL", NOTHING, NOTHING),
    "a deletion of 50 bases, false": ("INDEL", NOTHING, NOTHING),
    "a deletion over an open base": ("INDEL", FOUND, ONE),
    "an insertion after an open base": ("INDEL", FOUND, ONE),
    "a deletion after an open base, which is false": ("INDEL", FALSE, (0, 0, 0, 1, 0, 0)),
}


def expected(kind, scorer, cases=CASES):
    """The sum of what the cases add for one type of variant."""
    total = [0] * 6
    for case in cases:
        kinds, *added = EXPECTED[case]
        variants = {kinds: 1} if isinstance(kinds, str) else kinds
        total = [count + variants.get(kind, 0) * more for count, more in zip(total, added[scorer])]
    return total


@pytest.fixture
def results(run_directory, runtime_image, tmp_path):
    """Score constructed callsets as the example does, and return the directory with the results."""
    image = runtime_image("gwflow-ont-score-small")

    def results(cases=None, profile=None, **callsets):
        made = (MADE["callsets"](cases.values()) if cases else {}) | callsets
        files = {}
        for name, text in made.items():
            in_image(image, tmp_path, f"bcftools view --no-version -Oz --write-index=tbi -o {name}.vcf.gz -", input=text)
            files |= {f"{name}.vcf.gz{suffix}": tmp_path / f"{name}.vcf.gz{suffix}" for suffix in ("", ".tbi")}
        if profile:
            files["profile.toml"] = profile
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run()
        run.wait()
        return run.results / "HG001"
    return results


@pytest.fixture
def scores(results):
    def scores(**changes):
        directory = results(**changes)
        documents = [json.loads((directory / name / "scores.json").read_text()) for name in ("happy", "vcfdist")]
        for document in documents:
            assert schema_problems(document, SCORES_SCHEMA) == []
        return documents
    return scores


def counts(document, columns, stratum="all"):
    return {row["type"]: [row[column] for column in columns] for row in document["rows"] if row["stratum"] == stratum}


def test_every_case_counts_as_worked_out_by_hand(scores):
    assert EXPECTED.keys() == CASES.keys()
    happy, vcfdist = scores()
    assert counts(happy, HAPPY) == {kind: expected(kind, 0) for kind in ("SNP", "INDEL")}
    assert counts(vcfdist, VCFDIST) == {kind: expected(kind, 1) for kind in ("SNP", "INDEL")}
    for document, columns in ((happy, HAPPY), (vcfdist, VCFDIST)):
        assert counts(document, columns, "edge") == {"SNP": list(FOUND), "INDEL": [0] * 6}, "Only the variant on the last base of the stratum is in it"
        assert counts(document, columns, "nothing") == {"SNP": [0] * 6, "INDEL": [0] * 6}
        sizes = {row["stratum"]: row["confident_bases"] for row in document["rows"]}
        assert sizes == {"all": 25000 + 9000 + 5000, "edge": 1000, "nothing": 100, "outside": 0}
        nothing = next(row for row in document["rows"] if row["stratum"] == "nothing")
        assert nothing["recall"] == {"value": None, "reason": "no truth variants to score"}
        assert nothing["precision"] == {"value": None, "reason": "no calls to score"}


def test_the_documents_say_what_was_scored_and_what_was_left_out(scores):
    happy, vcfdist = scores()
    for document, scorer, unit in ((happy, "hap.py with vcfeval", "variants"), (vcfdist, "vcfdist", "alleles")):
        assert {name: document[name] for name in ("genome", "purpose", "callset", "truth", "scorer", "unit", "min_sv_length")} == {
            "genome": "HG001", "purpose": "fit", "callset": "HG001.example", "truth": "an invented truth", "scorer": scorer, "unit": unit, "min_sv_length": 50}
        # The truth has regions on three chromosomes. Without this and the reads, nobody could tell what a claim from these scores is about.
        assert document["truth_chromosomes"] == ["chr1", "chrX", "chrY"]
        assert document["origin"] == {"depth": 30, "seed": 1, "pipeline": "invented", "science_profile_sha256": "0" * 64, "campaign_sha256": "1" * 64,
                                      "runs": [{"run_id": "invented", "basecall_model": "invented", "modified_base_model": "invented"}]}
        # Counted by hand in CASES.
        truth = {"records": 26, "not_pass": 0, "no_alternative": 0, "symbolic": 0, "large": 1, "scored": 25,
                 "haploid": 3, "half_missing": 0, "spanning_deletion": 1, "unphased": 0}
        calls = {"records": 30, "not_pass": 2, "no_alternative": 0, "symbolic": 0, "large": 1, "scored": 27,
                 "haploid": 2, "half_missing": 3, "spanning_deletion": 1, "unphased": 21}
        assert document["input"] == {"truth": truth, "calls": calls}
    assert any("arbitrary" in limitation for limitation in vcfdist["limitations"])
    assert any("trained on this genome" in limitation for limitation in happy["limitations"])


def test_an_empty_callset_misses_everything_and_has_no_precision(scores):
    # The truth has 25 variants of less than 50 bases. Of these, 4 are on both copies and 3 have a different allele on each, which gives 32 alleles.
    for document, truth in zip(scores(calls=MADE["vcf"]([])), (25, 32)):
        rows = {row["type"]: row for row in document["rows"] if row["stratum"] == "all"}
        assert sum(row["truth_fn"] for row in rows.values()) == truth
        for row in rows.values():
            assert (row["truth_tp"], row["calls_tp"], row["calls_fp"]) == (0, 0, 0)
            assert row["recall"] == {"value": 0, "reason": None}
            assert row["precision"] == {"value": None, "reason": "no calls to score"}


def test_every_error_has_a_line(results):
    with gzip.open(results() / "happy/errors.tsv.gz", "rt") as stream:
        rows = [*csv.DictReader(stream, delimiter="\t")]
    found = {(row["result"], row["chromosome"], int(row["start"]), int(row["end"]), row["type"], int(row["length"]), row["genotype"]) for row in rows}
    # Every case whose counts have a missed variant or a false call. The positions count from 0.
    missed = {("chr1", 1199, "wrong"), ("chr1", 1399, "wrong"), ("chr1", 1599, "."), ("chr1", 5999, "."), ("chr1", 6199, "."), ("chr1", 7799, "wrong"), ("chrX", 2999, "wrong")}
    false = {("chr1", 1199, "wrong"), ("chr1", 1399, "wrong"), ("chr1", 1799, "."), ("chr1", 7799, "wrong"), ("chrX", 2999, "wrong"), ("chrY", 999, ".")}
    assert found == {
        *(("missed", chromosome, start, start + 1, "SNP", 0, genotype) for chromosome, start, genotype in missed),
        *(("false", chromosome, start, start + 1, "SNP", 0, genotype) for chromosome, start, genotype in false),
        ("false", "chr1", 11400, 11403, "INDEL", 3, ".")}
    assert len(rows) == len(found)
    ref, first, second = MADE["base"](7800), *(MADE[name][MADE["base"](7800)] for name in ("NEXT", "OTHER"))
    # The truth has two alleles there, and the call has one of them.
    assert {(row["side"], row["id"], row["strata"]) for row in rows if row["start"] == "7799"} == {
        ("truth", "+".join(f"chr1:7799:{ref}>{alt}" for alt in sorted([first, second])), "."), ("calls", f"chr1:7799:{ref}>{first}", ".")}


def test_the_caller_of_the_task_chooses_the_filters_that_are_calls(results):
    """The merged callset has a dot in FILTER, and the final one has its tier there."""
    cases = {"merged": ([MADE["snp"](1000, "0|1"), MADE["snp"](1400, "0|1")],
                        [MADE["snp"](1000, "0/1", "."), MADE["snp"](1400, "0/1", "check"), MADE["snp"](1800, "0/1", "PASS")])}
    profile = (EXAMPLE / "profile.toml").read_text()
    for filters, expected in (('"PASS"', (0, 2, 0, 1)), ('"PASS", "."', (1, 1, 1, 1)), ('"check"', (1, 1, 1, 0))):
        document = json.loads((results(cases, profile.replace('filters = ["PASS"]', f"filters = [{filters}]")) / "happy/scores.json").read_text())
        assert counts(document, HAPPY)["SNP"][:4] == [*expected], filters


def phased_callsets():
    """24 variants, 500 bases apart, that the truth has on the second copy. The calls have three blocks with one switch and one flip, and other variants in between."""
    positions = [12000 + 500 * number for number in range(24)]
    truth = {position: "0|1" for position in positions} | {17000: "1|1", 18000: "0/1"}
    calls = {}
    for number, position in enumerate(positions):
        block = 12000 if number < 8 else 16000 if number < 14 else 19000
        # The first block switches in the middle. The second is swapped as a whole, which is no error. The third has one wrong variant.
        swapped = {12000: number >= 4, 16000: True, 19000: position == 20500}[block]
        calls[position] = "1|0" if swapped else "0|1", block
    del calls[21500]  # Missed
    calls |= {13000: ("0/1", None), 17000: ("1|1", None), 23000: ("0/1", None), 23500: ("0/1", None), 12250: ("0|1", 12000)}  # The last one is false.
    return {"cases": {"phased": ([snp(position, genotype) for position, genotype in truth.items()],
                                 [snp(position, genotype, phase_set=block) for position, (genotype, block) in calls.items()])}}


def test_the_places_where_the_phase_changes_inside_a_block_are_counted(results):
    directory = results(**phased_callsets()) / "phase_errors"
    document = json.loads((directory / "phase.json").read_text())
    # The blocks have 8, 6, and 8 variants of the truth. Of each, one has no phase in the calls, is on both copies, or is missed. One more has no phase in the truth.
    assert document["compared"] == {"groups": 7 + 4 + 7, "blocks": 3, "neighbors": 6 + 3 + 6}
    # A flip is wrong for the neighbor on each side of it.
    assert document["errors"] == {"switches": 1, "flips": 1, "wrong_neighbors": 3}
    assert document["error_rate"] == {"value": 3 / 15, "reason": None}
    assert (document["genome"], document["callset"], document["scorer"]) == ("HG001", "HG001.example", "vcfdist")
    assert document["input"]["calls"]["unphased"] == 3 and document["input"]["truth"]["unphased"] == 1
    with (directory / "errors.tsv").open() as lines:
        errors = [(row["type"], row["chromosome"], int(row["start"]), int(row["end"])) for row in csv.DictReader(lines, delimiter="\t")]
    for (kind, chromosome, start, end), (expected_kind, before, after) in zip(
            errors, [("switch", 13500, 14000), ("flip_start", 20000, 20500), ("flip_end", 20500, 21000)], strict=True):
        assert (kind, chromosome) == (expected_kind, "chr1") and before <= start < end < after, "Each line is the place between two neighbors"


@pytest.mark.parametrize("calls", [[], [MADE["snp"](1000, "0/1")]], ids=["no variant", "no phase"])
def test_without_a_phase_there_is_no_rate(results, calls):
    directory = results(calls=MADE["vcf"](calls)) / "phase_errors"
    document = json.loads((directory / "phase.json").read_text())
    assert document["compared"] == {"groups": 0, "blocks": 0, "neighbors": 0}
    assert document["error_rate"] == {"value": None, "reason": "no two variants in one phase block to compare"}
