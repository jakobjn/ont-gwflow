"""Whether the laboratory learns that the samples of a family do not fit together, and what a normal family looks like at a low depth."""

import json
from pathlib import Path

import pytest
from gwflow_ont_family_result import CHECK_SCHEMA
from gwflow_ont_samples import schema_problems
from invented_families import Family

# The invented genome is small, so its parts are longer than in production, and have fewer variants.
PARAMETERS = {"min_genotype_quality": 20, "part_length": 1_000_000, "min_informative": 8, "min_parts": 100, "max_shared_errors": 0.15, "fits_up_to": 0.05, "does_not_fit_from": 0.1,
              "max_equal_share": 0.8, "segment_parts": 5, "min_segment_share": 0.1}


@pytest.fixture
def check(run_directory, runtime_image):
    """Check families. Each has the files of its people by role, as Family.calls gives them. Return the run directory and check.json of each family."""
    def check(families, **parameters):
        given = {"families.json": {"parameters": PARAMETERS | parameters, "families": {}}}
        for family, people in families.items():
            given["families.json"]["families"][family] = {role: f"S_{role}" for role in people}
            for role, (vcf, places, findings) in people.items():
                given |= {f"{family}/S_{role}/{name}": content for name, content in {"integrated.vcf.gz": vcf, "callable.bed.gz": places, "findings.json": findings, "unused": "unused"}.items()}
        run = run_directory(Path(__file__).with_name("checks.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-inheritance")}, cores=3, memory="12g")
        run.run()
        run.wait()
        found = {family: json.loads((run.results / family / "check.json").read_text()) for family in families}
        for document in found.values():
            assert schema_problems(document, CHECK_SCHEMA) == []
        return run, found
    return check


def test_a_parent_fits_and_a_stranger_does_not(check):
    family = Family()
    child, mother = family.calls(family.child, 30), family.calls(family.mother, 30)
    run, found = check({"F1": {"child": child, "mother": mother, "father": family.calls(family.father, 30, "XY")},
                        "F2": {"child": child, "mother": mother, "father": family.calls(family.stranger, 30, "XY")}})
    versions = json.loads((run.results / "F1/versions.json").read_text())
    assert versions["python"] and "1.25" in versions["bgzip"]
    assert {name: document["outcome"] for name, document in found.items()} == {"F1": "fits", "F2": "does_not_fit"}
    assert found["F1"]["samples"] == {"child": "S_child", "mother": "S_mother", "father": "S_father"}
    pairs = {(name, pair["parent"]): pair for name, document in found.items() for pair in document["pairs"]}
    assert {place: pair["outcome"] for place, pair in pairs.items()} == {
        ("F1", "mother"): "fits", ("F1", "father"): "fits", ("F2", "mother"): "fits", ("F2", "father"): "does_not_fit"}
    assert all(pairs[place]["share"] == 0 for place in pairs if place != ("F2", "father")) and pairs["F2", "father"]["share"] > 0.9
    # The numbers for each chromosome are the Mendelian error report. All of them together are those of the pair.
    for pair in pairs.values():
        assert len(pair["chromosomes"]) == 22 and [sum(row[name] for row in pair["chromosomes"]) for name in ("informative", "not_shared")] == [pair["informative"], pair["not_shared"]]


def test_few_reads_do_not_make_a_stranger_of_a_parent(check):
    """As many variants in each part as in a real genome. With few reads, a variant on one of two copies is often called on both.

    Below 6 reads, too few places are left, and nobody can tell. This is no alarm, but nobody may take it for a fit either.
    """
    roles, families = ("father", "brother", "uncle", "stranger"), {}
    for depth in (4, 6, 10):
        family = Family(depth, spacing=2500)
        people = {role: family.calls(getattr(family, role), depth) for role in ("child", *roles)}
        families |= {f"{role}_{depth}": {"child": people["child"], "father": people[role]} for role in roles}
    _, found = check(families, min_informative=20, part_length=4_000_000, min_parts=50)
    pairs = {name: document["pairs"][0] for name, document in found.items()}
    assert {name: pair["outcome"] for name, pair in pairs.items()} == {
        f"{role}_{depth}": "not_checked" if depth == 4 else "fits" if role == "father" else "does_not_fit" for depth in (4, 6, 10) for role in roles}


def test_errors_that_are_spread_evenly_raise_no_alarm(check):
    """A caller can be too sure of itself. Then a parent differs at some places everywhere, but has a copy in common in every part."""
    family = Family(spacing=2500)
    people = {role: family.calls(getattr(family, role), 10, min_quality=1) for role in ("child", "father", "brother")}
    _, found = check({role: {"child": people["child"], "father": people[role]} for role in ("father", "brother")}, min_genotype_quality=1, min_informative=20, part_length=4_000_000, min_parts=50)
    pair, = found["father"]["pairs"]
    assert pair["not_shared"] / pair["informative"] > 0.03 and pair["share"] == 0 and pair["outcome"] == "fits"
    assert found["brother"]["outcome"] == "does_not_fit"


def test_the_roles_and_the_same_person_twice(check):
    family = Family()
    child, mother, father = family.calls(family.child, 30, "XY"), family.calls(family.mother, 30), family.calls(family.father, 30, "XY")
    _, found = check({
        "swapped": {"child": child, "mother": family.calls(family.father, 30, "XY"), "father": family.calls(family.mother, 30)},
        "unclear": {"child": child, "mother": family.calls(family.mother, 30, "not_confident"), "father": father},
        "one_chrX": {"child": child, "mother": family.calls(family.mother, 30, "X"), "father": father},
        "twice": {"child": child, "mother": family.calls(family.child, 30), "father": father},
        "one_parent": {"child": child, "mother": mother},
    })
    assert {name: (document["outcome"], document["sex_chromosomes"]["outcome"]) for name, document in found.items()} == {
        "swapped": ("does_not_fit", "does_not_fit"), "unclear": ("fits", "not_checked"), "one_chrX": ("fits", "fits"), "twice": ("does_not_fit", "fits"), "one_parent": ("fits", "fits")}
    # Every pair fits after a swap of the two parents, so only the sex chromosomes show it.
    assert [pair["outcome"] for pair in found["swapped"]["pairs"]] == ["fits", "fits"]
    first, _ = found["twice"]["pairs"]
    assert first["share"] == 0 and first["equal_share"] > 0.95 and "same person" in first["reasons"][0]
    assert found["one_parent"]["samples"] == {"child": "S_child", "mother": "S_mother", "father": None} and len(found["one_parent"]["pairs"]) == 1


def test_too_few_variants_are_no_fit(check):
    family = Family()
    people = {"child": family.calls(family.child, 30), "mother": family.calls(family.mother, 30), "father": family.calls(family.stranger, 30, "XY")}
    _, found = check({"F1": people}, min_parts=100_000)
    assert found["F1"]["outcome"] == "not_checked" and {pair["share"] for pair in found["F1"]["pairs"]} == {None}


def test_a_chromosome_from_one_parent_is_a_finding_and_no_doubt_about_the_family(check):
    family = Family()
    mother, father = family.calls(family.mother, 30), family.calls(family.father, 30, "XY")
    both = family.child | {"chr7": family.mother["chr7"]}  # Two different copies of the mother
    twice = family.child | {"chr15": (family.father["chr15"][0],) * 2}  # The same copy of the father two times
    # One copy of the father is lost from 2 to 9 Mb. The callers say that every variant there is on both copies.
    copies = family.child["chr15"]
    lost = tuple(copies[0][number] if 2_000_000 < position <= 9_000_000 else base for number, (position, base) in enumerate(zip(family.sites, copies[1])))
    deletion = ["chr15", 2_000_001, "depth_1", "N", "<DEL>", ".", "check", "SVTYPE=DEL;END=9000000;CLASS=copy_number;EXPECTED_COPIES=2;ZYGOSITY=unknown", "GT", "./."]
    single = family.child | {"chr21": (family.child["chr21"][0],) * 2}
    _, found = check({
        "both": {"child": family.calls(both, 30), "mother": mother, "father": father},
        "twice": {"child": family.calls(twice, 30), "mother": mother, "father": father},
        "lost": {"child": family.calls(family.child | {"chr15": (copies[0], lost)}, 30, records=[deletion]), "mother": mother, "father": father},
        "single": {"child": family.calls(single, 30, copies={"chr21": 1}), "mother": mother, "father": father},
    })
    assert {document["outcome"] for document in found.values()} == {"fits"}
    segments = {name: [(part["chromosome"], part["start"], part["end"], part["missing"], part["kind"]) for part in document["segments"]] for name, document in found.items()}
    assert segments == {"both": [("chr7", 0, 20_000_000, "father", "one_parent")], "twice": [("chr15", 0, 20_000_000, "mother", "one_parent")],
                        "lost": [("chr15", 2_000_000, 9_000_000, "father", "missing_copy")], "single": [("chr21", 0, 20_000_000, "father", "missing_copy")]}


def test_the_messages_name_no_result(check):
    family = Family()
    run, found = check({"F1": {"child": family.calls(family.child, 30), "mother": family.calls(family.stranger, 30)}})
    assert found["F1"]["outcome"] == "does_not_fit"
    logs = "".join(path.read_text() for path in run.path.rglob("*") if path.is_file() and path.suffix in (".stdout", ".stderr", ".log") and "workers" not in path.name)
    assert not {"does_not_fit", "S_child", "S_mother"} & {*logs.split()} and all(word not in logs for word in ("fit", "share", "S_child"))
