"""Score the example's structural variants with the real scorers, and compare the counts with those that were worked out by hand for each case."""

import csv
import gzip
import json
import random
import runpy
from pathlib import Path

import pytest
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import SV_SCORES_SCHEMA
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_callsets.py")
CASES = MADE["CASES"]

TRUVARI = "truvari__HG002.example"
COLUMNS = ("truth_tp", "truth_fn", "calls_tp", "calls_fp", "outside_confident", "truth_tp_refined", "calls_tp_refined",
           "genotype_right", "genotype_wrong", "genotype_missing", "genotype_not_compared")
FOUND = {"truth_tp": 1, "calls_tp": 1, "genotype_right": 1}
WRONG_GENOTYPE = {"truth_tp": 1, "calls_tp": 1, "genotype_wrong": 1}
REFINED = {"truth_tp": 2, "calls_tp": 1, "truth_tp_refined": 2, "calls_tp_refined": 1, "genotype_not_compared": 2}

EXPECTED = {
    # Case: the type of its variants, and what it adds.
    "the same deletion": ("DEL", FOUND),
    "a deletion with other ends": ("DEL", FOUND),
    "the same insertion on both copies": ("INS", FOUND),
    "missed": ("DEL", {"truth_fn": 1}),
    "false": ("DEL", {"calls_fp": 1}),
    "a false deletion over a gap in the confident regions": ("DEL", {"calls_fp": 1}),  # 9000 of its 15000 bases are confident.
    "false outside the confident regions": ("INS", {"outside_confident": 1}),
    "another sequence at the same place": ("INS", {"truth_fn": 1, "calls_fp": 1}),
    "an insertion written in another way": ("INS", REFINED),
    "one copy called as two": ("DEL", WRONG_GENOTYPE),
    "called with the genotype of the reference": ("DEL", WRONG_GENOTYPE),
    "called without a genotype": ("DEL", {"truth_tp": 1, "calls_tp": 1, "genotype_missing": 1}),
    "filtered by its caller": ("DEL", {"truth_fn": 1}),
    "a deletion with an open base": ("DEL", FOUND),
    "an insertion written in another way, near an open base": ("INS", REFINED),
    "a deletion without its bases": ("DEL", FOUND),
    "a duplication": ("INS", FOUND),
    "an insertion without its bases": ("INS", FOUND),
    "an insertion without a length": ("INS", {"truth_fn": 1}),
    "types without a truth": ("INS", {}),
    "a true insertion shorter than the limit": ("INS", {"calls_tp": 1}),
    "two alleles in one record": ("INS", {"truth_tp": 2, "calls_tp": 2, "genotype_right": 2}),
    "two almost equal alleles called as one": ("INS", {"truth_tp": 2, "calls_tp": 1, "genotype_right": 2}),
    "false where the truth has no variant": ("INS", {"calls_fp": 1}),
    "called twice": ("DEL", FOUND | {"calls_fp": 1}),
    "haploid chrX": ("DEL", FOUND),
    "haploid chrX, called as heterozygous": ("DEL", WRONG_GENOTYPE),
    "a true deletion over the edge of a confident region": ("DEL", {"calls_tp": 1}),
}


def expected(kind, cases=CASES):
    """The sum of what the cases add for one type of variant."""
    return {column: sum(EXPECTED[case][1].get(column, 0) for case in cases if EXPECTED[case][0] == kind) for column in COLUMNS}


def counts(document, stratum="all", size="all"):
    return {row["type"]: {column: row[column] for column in COLUMNS} for row in document["rows"] if (row["stratum"], row["size"]) == (stratum, size)}


@pytest.fixture
def scored(run_directory, runtime_image, tmp_path):
    """Score callsets as the example does, and return the directory with the results."""
    image = runtime_image("gwflow-ont-score-svs")

    def scored(*tasks, cases=None, files=None, **callsets):
        """`cases` replaces the cases of the example, `callsets` the text of a VCF by its name, and `files` any other file."""
        files = dict(files or {})
        for name, text in ((MADE["callsets"](cases.values()) if cases else {}) | callsets).items():
            in_image(image, tmp_path, f"bcftools view --no-version -Oz --write-index=tbi -o {name}.vcf.gz -", input=text)
            files |= {f"{name}.vcf.gz{suffix}": tmp_path / f"{name}.vcf.gz{suffix}" for suffix in ("", ".tbi")}
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run(*tasks)
        run.wait(*tasks)
        return run.results / "HG002"
    return scored


@pytest.fixture
def truvari(scored):
    """Score callsets with Truvari, and return the scores document and the events."""
    def truvari(**changes):
        results = scored(TRUVARI, **changes) / "truvari"
        document = json.loads((results / "scores.json").read_text())
        assert schema_problems(document, SV_SCORES_SCHEMA) == []
        with gzip.open(results / "events.tsv.gz", "rt") as stream:
            return document, [*csv.DictReader(stream, delimiter="\t")]
    return truvari


def test_every_case_counts_as_worked_out_by_hand(truvari):
    assert EXPECTED.keys() == CASES.keys()
    document, _ = truvari()
    assert counts(document) == {kind: expected(kind) for kind in ("DEL", "INS")}


def test_strata_and_sizes(truvari):
    document, _ = truvari()
    nothing = dict.fromkeys(COLUMNS, 0)
    # The stratum has half of the first deletion, one base less than half of the second one, and an insertion at its last base.
    assert counts(document, "edge") == {"DEL": nothing | FOUND, "INS": nothing | FOUND}
    assert counts(document, "repeats") == {"DEL": nothing, "INS": nothing | {column: 2 * count for column, count in REFINED.items()}}
    assert counts(document, "nothing") == {"DEL": nothing, "INS": nothing}
    # Deletions by length, counted by hand in CASES.
    assert {size: (row["DEL"]["truth_tp"], row["DEL"]["truth_fn"], row["DEL"]["calls_tp"], row["DEL"]["calls_fp"])
            for size in ("50-99", "100-999", "1000-9999", "10000-99999", "100000+") for row in [counts(document, size=size)]} == {
        "50-99": (3, 1, 3, 0), "100-999": (6, 0, 7, 2), "1000-9999": (1, 1, 1, 0), "10000-99999": (0, 0, 0, 1), "100000+": (0, 0, 0, 0)}
    rows = {(row["stratum"], row["type"], row["size"]): row for row in document["rows"]}
    assert {name: rows[name, "DEL", "all"]["confident_bases"] for name in ("all", "repeats", "edge", "nothing")} == {
        "all": 30000 + 114000 + 10000 + 100000 + 30000, "repeats": 360 + 600, "edge": 850 + 849 + 1000, "nothing": 100}
    assert rows["edge", "DEL", "all"]["recall"] == {"value": 1, "reason": None}
    assert rows["nothing", "DEL", "all"]["recall"] == {"value": None, "reason": "no truth variants to score"}
    assert rows["nothing", "DEL", "all"]["precision"] == {"value": None, "reason": "no calls to score"}
    assert rows["all", "DEL", "50-99"]["recall"] == {"value": .75, "reason": None}


def test_the_document_says_what_was_scored_and_what_was_left_out(truvari):
    document, _ = truvari()
    assert {name: document[name] for name in ("genome", "purpose", "callset", "truth", "scorer", "min_length")} == {
        "genome": "HG002", "purpose": "fit", "callset": "HG002.example", "truth": "an invented truth", "scorer": "truvari", "min_length": 50}
    assert document["truth_chromosomes"] == ["chr1", "chr2", "chr3", "chrX"] and document["origin"]["runs"] == [
        {"run_id": "invented", "basecall_model": "invented", "modified_base_model": "invented"}]
    nothing = {"not_accepted": 0, "no_alternative": 0, "shorter": 0, "without_length": 0, "without_truth": [], "read_depth": 0, "not_a_copy": 0, "far": 0}
    # Counted by hand in CASES. One record of each side has two alleles. Only one call is more than 2 kb from the confident regions.
    assert document["input"] == {
        "truth": nothing | {"records": 26, "scored": 27},
        "calls": nothing | {"records": 29, "not_accepted": 1, "without_length": 1, "far": 1, "scored": 25,
                            "without_truth": [{"type": "BND", "count": 1}, {"type": "INV", "count": 1}]}}
    assert any("Inversions" in limitation for limitation in document["limitations"])


def test_every_event_has_a_line(truvari):
    _, events = truvari()
    rows = {row["id"] if row["side"] == "truth" else row["side"] + row["id"]: row for row in events}
    first = {"chromosome": "chr1", "start": "1000", "end": "1300", "type": "DEL", "length": "300", "id": "chr1:1000:DEL:300:1", "strata": "edge", "refined": "no", "called_as": "."}
    assert rows["chr1:1000:DEL:300:1"] == first | {"side": "truth", "result": "found", "genotype": "right"}
    assert rows["callschr1:1000:DEL:300:1"] == first | {"side": "calls", "result": "true", "genotype": "."}
    assert (rows["chr1:61240:INS:60:1"]["refined"], rows["chr1:61240:INS:60:1"]["genotype"]) == ("yes", "not_compared")
    # Every event that the scores count, and the true insertion that is shorter than the limit has no result.
    assert len(rows) == sum(expected(kind)[column] for kind in ("DEL", "INS") for column in COLUMNS[:5])


def test_an_empty_callset_misses_everything_and_has_no_precision(truvari):
    document, _ = truvari(calls=MADE["vcf"]([]))
    for row in document["rows"]:
        if (row["stratum"], row["size"]) == ("all", "all"):
            assert (row["truth_tp"], row["calls_tp"], row["calls_fp"]) == (0, 0, 0)
            assert row["truth_fn"] == expected(row["type"])["truth_tp"] + expected(row["type"])["truth_fn"]
            assert (row["recall"], row["precision"]) == ({"value": 0, "reason": None}, {"value": None, "reason": "no calls to score"})


def test_refinement_does_not_hide_a_false_call_of_the_same_region(truvari, monkeypatch):
    """Each case has the same truth in a tandem repeat of its own: two insertions of 60 bases, which the right call writes as one of 120 bases."""
    unit, bases, novel, insertion = (MADE[name] for name in ("UNIT", "bases", "novel", "insertion"))
    random_bases = "".join(random.Random("repeats").choices("ACGT", k=9640))
    monkeypatch.setitem(MADE["GENOME"], "chr3", (random_bases[:5000] + unit * 6 + random_bases[5000:]) * 6)

    def right(repeat, length=120):
        return insertion(repeat + 60, (unit * 3)[:length], "0/1", "chr3")

    def split(repeat):
        """30 new bases, 12 bases of the reference, and 30 new bases. The alignment makes two insertions of 30 bases of it, and each is below the limit of 50."""
        place = repeat - 200
        alt = bases(place, 1, "chr3") + novel("x", 30) + bases(place + 1, 12, "chr3") + novel("y", 30)
        return MADE["record"](place, bases(place, 13, "chr3"), alt, "0/1", chromosome="chr3")

    refined, missed, true, false = ("found", "yes"), ("missed", "no"), ("true", "yes"), ("false", "no")
    regions = [
        (lambda repeat: [right(repeat)], [refined, refined, true]),
        # 10 bases are left over. No variant is wrong, because 30% of the shortest one are 18 bases.
        (lambda repeat: [right(repeat, 110)], [refined, refined, true]),
        # 25 bases are left over. They make one of the two variants wrong, but not the call, because 30% of its 95 bases are 28.
        (lambda repeat: [right(repeat, 95)], [refined, missed, true]),
        # The 60 bases of the false call are left over. They make it false, and nothing is left for the right one.
        (lambda repeat: [right(repeat), split(repeat)], [refined, refined, true, false]),
        # Nobody can align a call without bases, so the region is not refined.
        (lambda repeat: [right(repeat), MADE["symbolic"]("INS", repeat - 200, 500, "0/1", "chr3")], [missed, missed, false, false]),
        # One copy too many. How much of the truth the aligner finds in it is its own choice, but the call is false.
        (lambda repeat: [right(repeat, 180)], [false]),
    ]
    cases, repeats = {}, [5000 + 10000 * number for number in range(len(regions))]
    for repeat, (calls, _) in zip(repeats, regions):
        cases[repeat] = [insertion(repeat, unit, "0|1", "chr3"), insertion(repeat + 240, unit, "0|1", "chr3")], calls(repeat)
    _, events = truvari(cases=cases, files=MADE["reference"](MADE["GENOME"]))
    for repeat, (_, expected) in zip(repeats, regions):
        found = [(event["result"], event["refined"]) for event in events if abs(int(event["start"]) - repeat) < 5000]
        if len(expected) == 1:
            found = [result for result in found if result[0] in ("true", "false")]
        assert sorted(found) == sorted(expected), repeat


def test_false_calls_above_100_kb_count(truvari, monkeypatch):
    """Truvari itself leaves out calls above 50 kb, and calls that are not inside one confident region."""
    genome = MADE["GENOME"] | {"chr3": "".join(random.Random("long").choices("ACGT", k=500_000))}
    monkeypatch.setitem(MADE["GENOME"], "chr3", genome["chr3"])
    symbolic, deletion = MADE["symbolic"], MADE["deletion"]
    cases = {
        "true": ([deletion(10_000, 120_000, "0|1", "chr3")], [symbolic("DEL", 10_050, 119_900, "0/1", "chr3")]),
        "false, over a gap in the confident regions": ([], [symbolic("DEL", 150_000, 110_000, "0/1", "chr3")]),
        "false duplication": ([], [symbolic("DUP", 280_000, 101_000, "./.", "chr3")]),
        "false, and longer than anything whose bases are read": ([], [symbolic("DEL", 270_000, 220_000, "0/1", "chr3")]),
    }
    files = MADE["reference"](genome) | {"regions.bed": "chr3\t0\t200000\nchr3\t200500\t500000\n"}
    found = counts(truvari(cases=cases, files=files)[0], size="100000+")
    nothing = dict.fromkeys(COLUMNS, 0)
    assert found == {"DEL": nothing | FOUND | {"calls_fp": 2}, "INS": nothing | {"calls_fp": 1}}


def test_only_the_chosen_filters_are_calls_and_read_depth_is_left_out(truvari):
    """The final callset has its tier in FILTER, and holds copy-number variants whose ends are those of large bins."""
    deletion, symbolic = MADE["deletion"], MADE["symbolic"]
    truth = [deletion(1000, 300, "0|1"), deletion(20000, 5000, "0|1")]
    calls = [deletion(1000, 300, "0/1"), deletion(9000, 100, "0/1", filter="check"), deletion(20000, 5000, "0/1", filter="check")]
    # A record of the read depth names the evidence of a structural variant that is the same event, and the other way round. The callers tell them apart.
    def found_by(record, evidence):
        return (*record[:5], f"{record[5]};{evidence}", record[6])
    calls[2] = found_by(calls[2], "ERROR_MODES=read_signatures,read_depth;CALLERS=sniffles2,longcalld")
    depth = found_by(symbolic("DEL", 18000, 9000, "./.", filter="check"), "ERROR_MODES=read_depth,read_signatures;CALLERS=qdnaseq,cnvpytor")
    profile = (EXAMPLE / "profile.toml").read_text()
    for filters, result, taken in (("PASS", (1, 1, 1, 0), (3, 0)), ("check", (1, 1, 1, 1), (1, 1)), ('PASS", "check', (2, 0, 2, 1), (0, 1))):
        document, _ = truvari(cases={"tiers": (truth, [*calls, depth])}, files={"profile.toml": profile.replace('"PASS", "."', f'"{filters}"')})
        assert tuple(counts(document)["DEL"][column] for column in COLUMNS[:4]) == result
        assert tuple(document["input"]["calls"][name] for name in ("not_accepted", "read_depth")) == taken


LARGE_COLUMNS = [column for column in COLUMNS if not column.endswith("_refined")]
LARGE_EXPECTED = {
    "a deletion with other ends": {"DEL": FOUND},
    "a deletion found in two parts": {"DEL": FOUND | {"calls_tp": 2}},
    "a deletion called far too long": {"DEL": {"truth_fn": 1, "calls_fp": 1}},  # 3000 of its 8000 bases are true.
    "a duplication": {"DUP": FOUND},
    "a duplication written after its copy": {"DUP": WRONG_GENOTYPE},
    "an insertion of new bases, called as a duplication": {"DUP": {"calls_fp": 1}},
    "a deletion called as a duplication": {"DEL": {"truth_fn": 1}, "DUP": {"calls_fp": 1}},
    "a true deletion shorter than the limit": {"DEL": {"calls_tp": 1}},
    "missed": {"DEL": {"truth_fn": 1}},
    "two equal alleles in two records": {"DEL": FOUND},
    "false, mostly in a confident region": {"DEL": {"calls_fp": 1}},
    "false, mostly outside": {"DEL": {"outside_confident": 1}},
    "haploid chrX": {"DEL": FOUND},
    "haploid chrX, with a copy left": {"DEL": WRONG_GENOTYPE},
    "without a number of copies": {"DEL": {"truth_tp": 1, "calls_tp": 1, "genotype_missing": 1}},
    "on a chromosome that was not judged": {"DEL": {"truth_fn": 1}},
}


def large_expected(kind, **more):
    return {column: sum(added.get(kind, {}).get(column, 0) for added in LARGE_EXPECTED.values()) + more.get(column, 0) for column in LARGE_COLUMNS}


def large_counts(document, **options):
    return {kind: {column: row[column] for column in LARGE_COLUMNS} for kind, row in counts(document, **options).items()}


def test_every_large_case_counts_as_worked_out_by_hand(scored):
    assert LARGE_EXPECTED.keys() == MADE["LARGE_CASES"].keys()
    results = scored("overlap*")
    # The merged callset also has the false duplication of the second caller.
    for name, more in (("large", {}), ("qdnaseq", {}), ("read_depth", {"calls_fp": 1})):
        document = json.loads((results / f"overlap_{name}/scores.json").read_text())
        assert schema_problems(document, SV_SCORES_SCHEMA) == []
        assert (document["scorer"], document["min_length"], document["callset"]) == ("overlap", 2000, f"HG002.{name}")
        assert large_counts(document) == {"DEL": large_expected("DEL"), "DUP": large_expected("DUP", **more)}, name
        assert all(row["truth_tp_refined"] is None for row in document["rows"])
