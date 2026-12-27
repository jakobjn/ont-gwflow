"""A locus that was not judged must never look like a locus without a finding."""

import json

import pytest
from gwflow_ont_module_result import Locus, ModuleResult, broken_rules
from gwflow_ont_module_result.result import read_copies
from karyotype_documents import karyotype

LOCI = [Locus("GENE1", "Copies of GENE1", ["GENE1", "GENE1P"], [("chr1", 100, 200), ("chr1", 500, 600)], decides=["structural"]), Locus("GENE2", "GENE2", decides=[])]


def result(judge, loci=LOCI):
    """What `judge` makes of the loci, as a reader gets it."""
    made = ModuleResult("example", "S1", [locus.record() for locus in loci], ["It is only an example."])
    judge(made)
    return made


def written(tmp_path, judge, **options):
    result(judge, **options).write(tmp_path / "result.json")
    return json.loads((tmp_path / "result.json").read_text())


def test_each_locus_has_its_state(tmp_path):
    def judge(made):
        made.assessed("GENE2")
        variants = [made.variant("chr1", 100, "N", "<DUP>", type="DUP", end=200), made.variant("chr1", 150, "A", "G", share=0.4, records=["v7"])]
        made.assessed("GENE1", [made.finding("copies", "There are 3 copies.", [("chr1", 100, 200)], variants, copies=3)])
        made.measure("read_n50", 12000)

    document = written(tmp_path, judge)
    first, second = document["loci"]  # In the order of the module, whatever was judged first
    assert (first["name"], first["state"], first["not_assessed"], first["genes"]) == ("GENE1", "finding", None, ["GENE1", "GENE1P"])
    assert first["findings"] == [{"kind": "copies", "summary": "There are 3 copies.", "details": {"copies": 3},
                                  "regions": [{"chromosome": "chr1", "start": 100, "end": 200}], "variants": [
                                      {"chromosome": "chr1", "position": 100, "reference": "N", "alternative": "<DUP>", "type": "DUP", "end": 200, "share": None, "records": []},
                                      {"chromosome": "chr1", "position": 150, "reference": "A", "alternative": "G", "type": None, "end": None, "share": 0.4, "records": ["v7"]}]}]
    assert (first["decides"], second["decides"]) == (["structural"], [])
    assert (second["state"], second["not_assessed"], second["findings"]) == ("no_finding", None, [])
    assert document["measurements"] == [{"metric": "read_n50", "value": 12000, "reason": None}]
    assert (document["module"], document["sample"], document["limitations"]) == ("example", "S1", ["It is only an example."])


@pytest.mark.parametrize("cause", ["switched_off", "gate_failed", "always"])
def test_a_locus_that_was_not_assessed_has_a_cause_and_no_list_of_findings(tmp_path, cause):
    def judge(made):
        made.assessed("GENE1")
        made.not_assessed("GENE2", cause, "The reads are too short.")

    locus = written(tmp_path, judge)["loci"][1]
    assert (locus["state"], locus["not_assessed"], locus["findings"]) == (
        "not_assessed", {"cause": cause, "reason": "The reads are too short."}, None)


def judge_all(made):
    made.assessed("GENE1")
    made.assessed("GENE2")


@pytest.mark.parametrize("judge, reason", [
    (lambda made: made.assessed("GENE1"), "GENE2"),  # The module forgot it, or crashed inside
    (lambda made: (judge_all(made), made.not_assessed("GENE2", "gate_failed", "No reads.")), "GENE2"),
    (lambda made: (judge_all(made), made.assessed("GENE3")), "GENE3"),
    (lambda made: (made.assessed("GENE1"), made.not_assessed("GENE2", "gate_failed", "")), "reason"),
    (lambda made: (made.assessed("GENE1"), made.not_assessed("GENE2", "unknown", "No reads.")), "unknown"),
], ids=["without a judgment", "judged twice", "unknown", "without a reason", "with an unknown cause"])
def test_no_document_is_written_if_a_locus_is(tmp_path, judge, reason):
    with pytest.raises(ValueError, match=reason):
        result(judge).write(tmp_path / "result.json")
    assert not [*tmp_path.iterdir()]


@pytest.mark.parametrize("change", [
    {"state": "no_finding", "findings": None}, {"state": "no_finding", "not_assessed": {"cause": "always", "reason": "Never."}}, {"state": "finding"},
    {"state": "not_assessed", "not_assessed": {"cause": "always", "reason": "Never."}}, {"name": "GENE1"},
    {"regions": [{"chromosome": "chr1", "start": 5, "end": 5}]},
])
def test_a_document_that_contradicts_itself_is_found(tmp_path, change):
    document = written(tmp_path, judge_all)
    assert broken_rules(document) == []
    document["loci"][1] |= change
    problem, = broken_rules(document)
    assert document["loci"][1]["name"] in problem


@pytest.mark.parametrize("options", [("GENE 1", "A gene"), ("GENE1", ""), ("GENE1", "A gene", (), [("chr1", 5, 5)]), ("GENE1", "A gene", (), [("", 1, 5)])])
def test_a_locus_without_a_name_or_a_place_is_refused(options):
    with pytest.raises(ValueError):
        Locus(*options, decides=[])


def test_a_locus_says_what_it_decides():
    """A module that only adds information must say so. Otherwise, nobody notices that a new module forgot it."""
    with pytest.raises(TypeError, match="decides"):
        Locus("GENE1", "A gene")
    for wrong in (["snv"], "small"):
        with pytest.raises(ValueError, match="decides"):
            Locus("GENE1", "A gene", decides=wrong)


@pytest.mark.parametrize("variant", [{"position": 100, "alternative": "<DEL>", "type": "DEL"}, {"position": 100, "alternative": "<DEL>", "type": "DEL", "end": 99}, {"position": 0, "alternative": "G"}])
def test_a_variant_without_a_place_is_found(tmp_path, variant):
    document = written(tmp_path, judge_all)
    document["loci"][1] |= {"state": "finding", "findings": [ModuleResult.finding("deletion", "Something is missing.", variants=[ModuleResult.variant("chr1", reference="N", **variant)])]}
    problem, = broken_rules(document)
    assert "GENE2" in problem and "variant" in problem


@pytest.mark.parametrize("person, expected", [
    ({"sexes": "XY", "chr21": 3}, {"chr1": 2, "chr21": 3, "chrX": 1, "chrY": 1}),
    ({"sexes": "XX", "chr15": 2.4}, {"chr1": 2, "chr15": None, "chrX": 2, "chrY": 0}),
    # The document has a clear number for chrY here. Nothing is assumed about it, because chrX is not clear.
    ({"sexes": "XY", "chrX": 1.4}, {"chr1": 2, "chrX": None, "chrY": None}),
], ids=["clear", "an unclear autosome", "an unclear chrX"])
def test_a_program_gets_no_guess_for_an_unclear_number_of_copies(tmp_path, person, expected):
    (tmp_path / "karyotype.json").write_text(json.dumps(karyotype(**person)))
    assert expected.items() <= read_copies(tmp_path / "karyotype.json").items()


def test_a_karyotype_of_another_version_is_no_karyotype(tmp_path):
    (tmp_path / "karyotype.json").write_text(json.dumps(karyotype() | {"schema_version": 2}))
    with pytest.raises(ValueError, match="schema version"):
        read_copies(tmp_path / "karyotype.json")
