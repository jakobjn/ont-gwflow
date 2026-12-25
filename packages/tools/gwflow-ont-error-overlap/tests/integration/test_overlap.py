"""Compare the invented tables of the example, and expect the numbers that follow from them by hand."""

import csv
import json
import runpy
from pathlib import Path

import pytest
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import ERROR_OVERLAP_SCHEMA

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_tables.py")
COLUMNS = ("truth", "missed_first", "missed_second", "missed_both", "missed_both_expected", "found_both",
           "false_first", "false_second", "false_first_shared", "false_second_shared", "false_first_near", "false_second_near")
EXPECTED = {
    ("HG002.deepvariant", "HG002.longcalld"): {
        # Both miss 5, and 100 * 20/100 * 10/100 = 2 would be chance. 100 - 20 - 10 + 5 = 75 are found by both.
        ("all", "SNP"): (100, 20, 10, 5, 2.0, 75, 5, 5, 2, 2, 3, 3),
        ("all", "INDEL"): (10, 1, 0, 0, 0.0, 9, 1, 1, 0, 0, 1, 1),
        # 4 and 2 of 8 are missed, so chance gives 1.
        ("repeats", "SNP"): (8, 4, 2, 2, 1.0, 4, 1, 1, 1, 1, 1, 1),
        ("repeats", "INDEL"): (0, 0, 0, 0, 0.0, 0, 0, 0, 0, 0, 0, 0),
    },
    ("HG002.sniffles2", "HG002.svpg"): {
        ("all", "DEL"): (50, 10, 10, 10, 2.0, 40, 5, 9, 2, 3, 4, 6),
        ("all", "INS"): (40, 8, 5, 2, 1.0, 29, 2, 1, 0, 0, 2, 1),
    },
    ("HG002.sniffles2", "HG002.longcalld"): {
        ("all", "DEL"): (50, 10, 0, 0, 0.0, 40, 5, 0, 0, 0, 0, 0),
        ("all", "INS"): (40, 8, 0, 0, 0.0, 32, 2, 0, 0, 0, 0, 0),
    },
    ("HG002.svpg", "HG002.longcalld"): {
        ("all", "DEL"): (50, 10, 0, 0, 0.0, 40, 9, 0, 0, 0, 0, 0),
        ("all", "INS"): (40, 5, 0, 0, 0.0, 35, 1, 0, 0, 0, 0, 0),
    },
}


@pytest.fixture
def compare(run_directory, runtime_image):
    image = runtime_image("gwflow-ont-error-overlap")

    def compare(group="*", files=None):
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run(f"error_overlap__HG002.{group}")
        run.wait(f"error_overlap__HG002.{group}")
        return run.results / "HG002"
    return compare


def test_every_pair_shares_the_errors_that_were_counted_by_hand(compare):
    results = compare()
    documents = [json.loads((results / group / "overlap.json").read_text()) for group in ("small", "svs")]
    assert [*schema_problems(documents[0], ERROR_OVERLAP_SCHEMA), *schema_problems(documents[1], ERROR_OVERLAP_SCHEMA)] == []
    pairs = {(pair["first"], pair["second"]): pair for document in documents for pair in document["pairs"]}
    assert {names: {(row["stratum"], row["type"]): tuple(row[column] for column in COLUMNS) for row in pair["rows"]} for names, pair in pairs.items()} == EXPECTED
    assert {names: pair["tiers_assume"] for names, pair in pairs.items()} == {
        ("HG002.deepvariant", "HG002.longcalld"): "independent", ("HG002.sniffles2", "HG002.svpg"): "shared",
        ("HG002.sniffles2", "HG002.longcalld"): "independent", ("HG002.svpg", "HG002.longcalld"): "independent"}

    snps, indels, _, nothing = pairs["HG002.deepvariant", "HG002.longcalld"]["rows"]
    # 5 / 2, and 2 false calls beside 75 right ones.
    assert snps["missed_ratio"]["value"] == 2.5 and snps["false_if_both"]["value"] == round(2 / 77, 6)
    # Two calls of Sniffles2 are the same event as three of SVPG. The larger number counts.
    assert pairs["HG002.sniffles2", "HG002.svpg"]["rows"][0]["false_if_both"]["value"] == round(3 / 43, 6)
    # Without a chance to miss a variant together, there is no ratio.
    assert indels["missed_ratio"]["value"] is None and indels["missed_ratio"]["reason"]
    assert indels["false_if_both"]["value"] == 0 and nothing["false_if_both"]["value"] is None

    # A person reads the same numbers in a table.
    with (results / "svs/overlap.tsv").open() as stream:
        rows = [*csv.DictReader(stream, delimiter="\t")]
    assert len(rows) == 6
    assert (rows[0]["first"], rows[0]["second"], rows[0]["tiers_assume"], rows[0]["type"]) == ("HG002.sniffles2", "HG002.svpg", "shared", "DEL")
    assert (rows[0]["missed_both"], rows[0]["missed_both_expected"], rows[0]["missed_ratio"], rows[0]["false_first_shared"]) == ("10", "2.0", "5.0", "2")
    assert rows[2]["missed_ratio"] == ""


@pytest.mark.parametrize("change", [{"truth": "another"}, {"genome": "HG003"}, {"scorer": "overlap"}, {"min_length": 60}, {"rows": 1}])
def test_tables_of_different_truths_are_not_compared(compare, change):
    document = json.loads((EXAMPLE / "svs/svpg.json").read_text())
    if "rows" in change:  # The truth has one deletion more.
        change = {"rows": [document["rows"][0] | {"truth_tp": document["rows"][0]["truth_tp"] + 1}, *document["rows"][1:]]}
    with pytest.raises(AssertionError, match="not scored against the same truth"):
        compare("svs", {"svs/svpg.json": json.dumps(document | change)})
