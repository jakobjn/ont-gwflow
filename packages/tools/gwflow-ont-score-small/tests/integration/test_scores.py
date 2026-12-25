"""Score the example's callset with the real hap.py and vcfdist, and compare the counts with those that were worked out by hand for each case."""

import json
import runpy
from pathlib import Path

import pytest
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import SCORES_SCHEMA
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_callsets.py")
CASES = MADE["CASES"]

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
    "one of two different alleles": ("SNP", WRONG_GENOTYPE, (1, 1, 1, 0, 0, 0)),
    "close variants on two copies, called without a phase": ({"SNP": 2}, FOUND, (.5, .5, .5, .5, .5, .5)),
    "close variants on two copies, called on one": ({"SNP": 2}, FOUND, (.5, .5, .5, .5, 0, 0)),
    "an insertion of 49 bases": ("INDEL", FOUND, ONE),
    "an insertion of 50 bases, missed": ("INDEL", NOTHING, NOTHING),
    "a deletion of 50 bases, false": ("INDEL", NOTHING, NOTHING),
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
def scores(run_directory, runtime_image, tmp_path):
    """Score constructed callsets as the example does."""
    image = runtime_image("gwflow-ont-score-small")

    def scores(cases=None, **callsets):
        made = (MADE["callsets"](cases.values()) if cases else {}) | callsets
        files = {}
        for name, text in made.items():
            in_image(image, tmp_path, f"bcftools view --no-version -Oz --write-index=tbi -o {name}.vcf.gz -", input=text)
            files |= {f"{name}.vcf.gz{suffix}": tmp_path / f"{name}.vcf.gz{suffix}" for suffix in ("", ".tbi")}
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run()
        run.wait()
        documents = [json.loads((run.results / f"HG001/{name}/scores.json").read_text()) for name in ("happy", "vcfdist")]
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
        # Counted by hand in CASES.
        truth = {"records": 23, "not_pass": 0, "no_alternative": 0, "symbolic": 0, "large": 1, "scored": 22,
                 "haploid": 3, "half_missing": 0, "spanning_deletion": 1, "unphased": 0}
        calls = {"records": 25, "not_pass": 2, "no_alternative": 0, "symbolic": 0, "large": 1, "scored": 22,
                 "haploid": 2, "half_missing": 1, "spanning_deletion": 1, "unphased": 16}
        assert document["input"] == {"truth": truth, "calls": calls}
    assert any("arbitrary" in limitation for limitation in vcfdist["limitations"])
    assert any("trained on this genome" in limitation for limitation in happy["limitations"])


def test_an_empty_callset_misses_everything_and_has_no_precision(scores):
    # The truth has 22 variants of less than 50 bases. Of these, 4 are on both copies and 2 have a different allele on each, which gives 28 alleles.
    for document, truth in zip(scores(calls=MADE["vcf"]([])), (22, 28)):
        rows = {row["type"]: row for row in document["rows"] if row["stratum"] == "all"}
        assert sum(row["truth_fn"] for row in rows.values()) == truth
        for row in rows.values():
            assert (row["truth_tp"], row["calls_tp"], row["calls_fp"]) == (0, 0, 0)
            assert row["recall"] == {"value": 0, "reason": None}
            assert row["precision"] == {"value": None, "reason": "no calls to score"}
