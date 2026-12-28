"""What the result says about each variant of a child, whose invented genome has one copy from each parent."""

import csv
import gzip
import json
import re
from pathlib import Path

import pytest
import synthetic_svs
from gwflow_ont_family_result import FAMILY_SCHEMA, INFO, JOINT_COLUMNS, NEW_COLUMNS
from gwflow_ont_samples import schema_problems
from invented_reads import GENOME, Family, joint_calls, prepare

PARAMETERS = {"max_distance": 500, "min_similarity": 0.7, "min_overlap": 0.5, "min_mapping_quality": 5, "long_run": 7, "votes_each_side": 5, "min_agreement": 0.8, "modules": ["repeats"]}
BOTH = {"mother": {"secondary_findings": True}, "father": {"secondary_findings": False}}


class Result:
    def __init__(self, directory):
        self.family = json.loads((directory / "family.json").read_text())
        assert schema_problems(self.family, FAMILY_SCHEMA) == []
        if self.family["state"] == "not_compared":
            return
        self.text = gzip.open(directory / "origins.vcf.gz", "rt").read()
        self.records = {}
        for fields in (line.split("\t") for line in self.text.splitlines() if line[0] != "#"):
            info = dict(item.partition("=")[::2] for item in fields[7].split(";"))
            assert {*info} <= {*INFO}
            self.records[fields[2]] = info
        self.new = self.table(directory / "new_variants.tsv", NEW_COLUMNS)
        self.joint = self.table(directory / "joint_calls.tsv", JOINT_COLUMNS)

    def table(self, path, columns):
        with path.open(newline="") as rows:
            reader = csv.DictReader(rows, delimiter="\t")
            assert reader.fieldnames == [*columns]
            return [*reader]

    def says(self, *names):
        """The answers for each record: where it is from, and what the mother and the father say."""
        return {name: tuple(self.records[name][field] for field in ("ORIGIN", "MOTHER", "FATHER")) for name in names or self.records}

    def of(self, field, *names):
        return {name: self.records[name].get(field) for name in names or self.records}


@pytest.fixture
def compare(run_directory, runtime_image, tmp_path):
    """Compare a family. Each case has its own check.json, and other parents if it says so. Return the run directory and the result of each case."""
    def compare(family, cases=None, files={}, **parameters):
        cases = cases or {"F1": {}}
        given = prepare(runtime_image("gwflow-ont-inheritance"), runtime_image("gwflow-ont-minimap2"), tmp_path, family) | files
        parents = {name: case.get("parents", BOTH) for name, case in cases.items()}
        given["family.json"] = {"parameters": PARAMETERS | parameters, "cases": {
            name: {"compared": case.get("compared") or [role for role, says in parents[name].items() if "cause" not in says], "joint": "joint.vcf.gz" in files} for name, case in cases.items()}}
        for name, case in cases.items():
            given[f"{name}.parents.json"] = parents[name]
            given[f"{name}.check.json"] = {"schema_version": 1, "outcome": case.get("outcome", "fits"), "segments": case.get("segments", [])}
        run = run_directory(Path(__file__).with_name("families.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-inheritance")}, cores=2, memory="4g")
        run.run()
        run.wait()
        return run, {name: Result(run.results / name) for name in cases}
    return compare


def test_where_a_small_variant_is_from(compare):
    family = Family()
    family.passed_on("of_mother", "chr1", 2000, "m1")
    family.passed_on("of_father", "chr1", 2500, "f1")
    family.passed_on("of_both", "chr1", 3000, "m1 f1 f2")
    family.passed_on("both_have_it", "chr1", 3500, "m1 f2")
    family.passed_on("sure_mother", "chr1", 4000, "m1 m2 f2")
    family.add("new", "chr1", 5000, "cf")
    family.add("in_few_reads", "chr1", 6200, "cm")
    family.show("mother", "in_few_reads", 3)
    family.add("hole", "chr1", 7000, "cm")
    family.holes.append(("mother", "chr1", 6990, 7010))
    family.passed_on("half", "chr1", 8200, "m1")
    family.say("child", "half", call="1/1:40:.", ZYGOSITY="homozygous")
    family.passed_on("checked", "chr1", 9000, "f1")
    family.say("father", "checked", tier="check")
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {
        "of_mother": ("mother", "some_copies", "absent"), "of_father": ("father", "absent", "some_copies"), "of_both": ("both", "some_copies", "every_copy"),
        "both_have_it": ("inherited", "some_copies", "some_copies"), "sure_mother": ("mother", "every_copy", "some_copies"), "new": ("new", "absent", "absent"),
        "in_few_reads": ("maybe_parent", "reads", "absent"), "hole": ("not_known", "not_known", "absent"), "half": ("half_explained", "some_copies", "absent"), "checked": ("father", "absent", "some_copies")}
    # The invented reads have no errors, so each of the 20 reads is of one kind.
    assert result.of("MOTHER_READS", "of_mother", "new", "in_few_reads", "hole") == {"of_mother": None, "new": "0,20,0", "in_few_reads": "3,17,0", "hole": "0,20,0"}
    assert result.of("CHILD_READS", "new", "in_few_reads") == {"new": "10,10,0", "in_few_reads": "10,10,0"} and result.records["half"]["FATHER_READS"] == "0,20,0"
    assert result.of("PARENT_NOTES", "hole", "checked", "new") == {"hole": "mother/not_callable", "checked": "father/check", "new": None}
    # The other variants of the block show on which copy a new one is.
    assert [result.of(field, "new", "in_few_reads", "both_have_it") for field in ("COPY", "COPY_BY", "COPY_VOTES")] == [
        {"new": "father", "in_few_reads": "mother", "both_have_it": "mother"}, dict.fromkeys(("new", "in_few_reads", "both_have_it"), "phase"), dict.fromkeys(("new", "in_few_reads", "both_have_it"), "4,0")]
    assert result.of("COPY", "of_mother", "of_both", "half") == {"of_mother": "mother", "of_both": "both", "half": None}
    assert [(row["id"], row["origin"], row["mother_reads_with"], row["mother_chance_missed"], row["father_chance_missed"]) for row in result.new] == [
        ("new", "new", "0", "9.5e-07", "9.5e-07"), ("in_few_reads", "maybe_parent", "3", ".", "9.5e-07")]
    assert result.family["state"] == "compared" and [parent["consent"]["secondary_findings"] for parent in result.family["parents"]] == [True, False]
    assert sum(row["records"] for row in result.family["origins"]) == len(result.records) == 10


def test_a_third_copy_can_have_the_variant_from_the_other_parent(compare):
    """The mother has it on every copy, so she gave it. With two copies in the child, the father did not, and with three nobody knows: one or two of them have it."""
    family = Family()
    for name, place in (("two_copies", 3000), ("three_copies", 5000), ("in_a_duplication", 14_000)):
        family.passed_on(name, "chr1", place, "m1 m2 f2")
    family.say("child", "three_copies", call="0/1/.:40:.", EXPECTED_COPIES="3")
    family.lines.append(("child", depth("doubled", "chr1", 13_000, 18_000, "DUP")))
    # Only one parent has these, so the number of copies does not matter.
    family.passed_on("of_mother", "chr1", 15_000, "m1 m2")
    _, found = compare(family)
    names = "two_copies", "three_copies", "in_a_duplication", "of_mother"
    assert found["F1"].says(*names) == {
        "two_copies": ("mother", "every_copy", "some_copies"), "three_copies": ("inherited", "every_copy", "some_copies"), "in_a_duplication": ("inherited", "every_copy", "some_copies"),
        "of_mother": ("mother", "every_copy", "absent")}


def test_the_same_sequence_can_be_written_in_different_ways(compare):
    family = Family()
    first, second = GENOME["chr1"][2199:2201], "".join("CGTA"["ACGT".index(base)] for base in GENOME["chr1"][2199:2201])
    # One record for two bases in the child, and one for each base in the mother
    family.add("both_bases", "chr1", 2200, "m1 cm", first, second)
    family.say("mother", "both_bases", id="base_1", position=2200, alleles=(first[0], second[0]))
    family.lines.append(("mother", ["chr1", 2201, "base_2", first[1], second[1], ".", "check", "CLASS=small;EXPECTED_COPIES=2;ZYGOSITY=heterozygous", "GT:GQ:PS", "1|0:40:1000"]))
    # The mother has the same two changes, but on different copies. No read of her has both.
    third, fourth = GENOME["chr1"][3399:3401], "".join("CGTA"["ACGT".index(base)] for base in GENOME["chr1"][3399:3401])
    family.add("not_together", "chr1", 3400, "cf", third, fourth)
    family.add("apart_1", "chr1", 3400, "m1", third[0], fourth[0])
    family.add("apart_2", "chr1", 3401, "m2", third[1], fourth[1])
    # The father's caller put the lost GATA at the end of the repeat, and that of the child at its start.
    family.passed_on("shorter", "chr1", 30_001, "f1", "GATA")
    family.say("father", "shorter", position=30_156, alleles=("AGATA", "A"))
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {"both_bases": ("mother", "some_copies", "absent"), "not_together": ("not_known", "not_known", "absent"), "shorter": ("father", "absent", "some_copies")}
    assert result.of("PARENT_NOTES") == {"both_bases": "mother/other_form,mother/check", "not_together": "mother/no_reads", "shorter": None}
    assert result.records["not_together"]["MOTHER_READS"] == "0,0,20" and "REPEAT" in result.records["shorter"]


def test_reads_of_a_long_run_of_one_base(compare):
    """The place has 12 A. Reads often have the wrong number of them, so a read counts only if it has the number of the variant or that of the reference."""
    family = Family()
    family.add("one_less", "chr1", 20_102, "cm", "A")
    family.add("two_less", "chr1", 20_102, "m2", "AA")
    family.say("mother", "two_less", call=None)
    family.show("father", "one_less", 4)
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {"one_less": ("maybe_parent", "absent", "reads")}
    record = result.records["one_less"]
    assert (record["CHILD_READS"], record["MOTHER_READS"], record["FATHER_READS"], record["RUN"]) == ("10,10,0", "0,10,10", "4,16,0", "12")
    row, = result.new
    # Reads that show neither say nothing, so they do not make the mother safer.
    assert (row["repeat"], row["mother_reads_other"], row["mother_chance_missed"], row["father_chance_missed"]) == ("yes", "10", "0.00098", ".")
    assert result.family["new_variants"]["groups"] == [{"kind": "indel", "origin": "maybe_parent", "tier": "PASS", "repeat": True, "records": 1}]


def symbolic(kind, first, last):
    """What a caller writes for a structural variant from the first to the last base, without the bases."""
    return {"position": first - 1, "alleles": ("N", f"<{kind}>"), "SVTYPE": kind, "END": last, "SVLEN": (first - last - 1) * (1 if kind == "DEL" else -1)}


def test_where_a_large_variant_is_from(compare):
    family, bases = Family(), GENOME["chr2"]
    family.passed_on("found_beside", "chr2", 5001, "f1", bases[5000:5300])
    family.say("father", "found_beside", **symbolic("DEL", 5081, 5360))
    family.passed_on("missed", "chr2", 9001, "f1", bases[9000:9400])
    family.say("father", "missed", call=None)
    # Longer than any read
    family.add("long", "chr2", 13_001, "cm", bases[13_000:18_000], **symbolic("DEL", 13_001, 18_000))
    family.add("inserted", "chr2", 21_201, "cf", "", GENOME["chr1"][50_000:50_400])
    family.show("mother", "inserted", 2)
    family.add("turned", "chr2", 25_001, "cm", bases[25_000:28_000], bases[25_000:28_000][::-1].translate(str.maketrans("ACGT", "TGCA")), **symbolic("INV", 25_001, 28_000))
    family.passed_on("doubled", "chr2", 34_001, "m1", "", bases[32_000:34_000], **symbolic("DUP", 32_001, 34_000))
    family.say("mother", "doubled", call=None)
    # One duplication, which a caller writes as an insertion at any place of the original in one person, and by its ends in the other
    family.passed_on("copied", "chr2", 37_801, "f1", "", bases[37_800:38_000] + bases[36_000:37_800])
    family.say("father", "copied", **symbolic("DUP", 36_001, 38_000))
    original = GENOME["chr1"][46_000:48_000]
    family.passed_on("copied_back", "chr1", 46_001, "m1", "", original, **symbolic("DUP", 46_001, 48_000))
    family.say("mother", "copied_back", position=47_400, alleles=(original[1399], original[1399:] + original[:1400]), SVTYPE="INS", END=47_400, SVLEN=2000)
    # A longer repeat in the child and its mother, with a different number in each
    family.add("repeat", "chr1", 30_001, "cf", "", "GATA" * 20)
    family.add("other_repeat", "chr1", 30_001, "m2", "", "GATA" * 15)
    family.add("nobody_looked", "chr1", 40_001, "cm", GENOME["chr1"][40_000:40_200])
    family.unanswered.append(("father", "chr1", 39_000, 40_100, "structural", "never_assessed", "never_assessed", "Nobody can say"))
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {
        "found_beside": ("father", "absent", "some_copies"), "missed": ("maybe_parent", "absent", "reads"), "long": ("new", "absent", "absent"), "inserted": ("maybe_parent", "reads", "absent"),
        "turned": ("new", "absent", "absent"), "doubled": ("maybe_parent", "reads", "absent"), "repeat": ("mother", "some_copies", "absent"), "nobody_looked": ("not_known", "absent", "not_known"),
        "copied": ("father", "absent", "some_copies"), "copied_back": ("mother", "some_copies", "absent")}
    assert result.of("PARENT_NOTES") == dict.fromkeys(result.records) | {"found_beside": "father/similar", "repeat": "mother/similar", "nobody_looked": "father/not_callable", "copied": "father/similar", "copied_back": "mother/similar"}
    numbers = {(name, person): [int(number) for number in record[f"{person}_READS"].split(",")] for name, record in result.records.items() for person in ("CHILD", "MOTHER", "FATHER")}
    # About half of the reads show what one of two copies has, and all of them are like the reference if no copy has it.
    for name in result.records:
        shows, reference, other = numbers[name, "CHILD"]
        assert shows >= 6 and reference >= 7 and other <= 3, name
    for name, person in (("long", "MOTHER"), ("long", "FATHER"), ("turned", "MOTHER"), ("turned", "FATHER"), ("missed", "MOTHER"), ("inserted", "FATHER"), ("repeat", "FATHER")):
        assert numbers[name, person][0] == numbers[name, person][2] == 0 and numbers[name, person][1] >= 14, (name, person)
    assert numbers["inserted", "MOTHER"][0] >= 1 and numbers["missed", "FATHER"][0] >= 6 and numbers["doubled", "MOTHER"][0] >= 5
    # Of the reads at an end of a long deletion on one of two copies, two thirds are from the normal copy.
    chances = {row["id"]: (float(row["mother_chance_missed"]), int(row["mother_reads_reference"])) for row in result.new if row["origin"] == "new"}
    assert {*chances} == {"long", "turned"} and abs(chances["long"][0] / (2 / 3) ** chances["long"][1] - 1) < 0.1 and abs(chances["turned"][0] * 2 ** chances["turned"][1] - 1) < 0.1


def test_a_translocation_that_only_the_reads_of_a_parent_show(compare):
    """A healthy parent can have both pieces of a translocation. This says how likely the next child gets it."""
    def record(name, contig, position, alternative):
        return [contig, position, name, "N", alternative, ".", "check", "CLASS=structural;EXPECTED_COPIES=2;ZYGOSITY=heterozygous;SVTYPE=BND", "GT:GQ:PS", "0/1:40:."]

    family = Family()
    family.join("child father", ("chr1", 45_000, 52_000), ("chr2", 30_000, 38_000))
    family.join("child", ("chr1", 15_000, 24_000), ("chr2", 12_000, 4_000))
    family.join("mother", ("chr1", 32_000, 38_000), ("chr2", 22_000, 28_000))
    family.join("child", ("chr1", 32_000, 38_000), ("chr2", 22_000, 28_000))
    family.lines += [("child", record("of_father", "chr1", 52_000, "N[chr2:30001[")), ("child", record("other_side", "chr2", 30_001, "]chr1:52000]N")), ("child", record("new", "chr1", 24_000, "N]chr2:12000]")),
                     ("child", record("called", "chr1", 38_000, "N[chr2:22001[")), ("mother", record("called_too", "chr1", 38_020, "N[chr2:22021["))]
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {"of_father": ("maybe_parent", "absent", "reads"), "other_side": ("maybe_parent", "absent", "reads"), "new": ("new", "absent", "absent"), "called": ("mother", "some_copies", "absent")}
    assert result.records["called"]["PARENT_NOTES"] == "mother/similar,mother/check"
    for record in result.records.values():
        assert int(record["CHILD_READS"].split(",")[0]) >= 6


def test_a_boy_has_his_chrX_from_his_mother_alone(compare):
    family = Family("XY")
    family.passed_on("from_her", "chrX", 15_000, "m1")
    family.add("father_has_it_too", "chrX", 16_200, "m1 cm f1")
    # It comes before the one on chr1, where both parents have fewer reads. A father who gives no copy is no reason for doubt.
    family.add("new_on_X", "chrX", 17_000, "cm")
    family.add("new_on_1", "chr1", 220, "cm")
    family.add("on_some_reads", "chrX", 18_200, "")
    family.say("child", "on_some_reads", call="0/1:40:.", tier="check", ZYGOSITY="contradiction")
    family.add("shared_region", "chrX", 5000, "m1 cm")
    family.add("shared_from_him", "chrX", 6200, "f2 cf")
    family.passed_on("on_Y", "chrY", 15_000, "f1")
    family.add("new_on_Y", "chrY", 16_200, "cf")
    family.add("in_mitochondria", "chrM", 5000, "m1 cm", SHARE="0.4")
    family.say("mother", "in_mitochondria", SHARE="0.07", tier="check")
    family.add("only_child", "chrM", 6200, "cm")
    family.show("mother", "only_child", 1)
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {
        "from_her": ("mother", "some_copies", "no_copy"), "father_has_it_too": ("mother", "some_copies", "no_copy"), "new_on_X": ("new", "absent", "no_copy"), "new_on_1": ("new", "absent", "absent"),
        "on_some_reads": ("new", "absent", "no_copy"), "shared_region": ("mother", "some_copies", "absent"), "shared_from_him": ("father", "absent", "some_copies"),
        "on_Y": ("father", "no_copy", "every_copy"), "new_on_Y": ("new", "no_copy", "absent"), "in_mitochondria": ("mother", "has", "no_copy"), "only_child": ("maybe_parent", "reads", "no_copy")}
    copies = {name: (record["COPY"], record["COPY_BY"]) for name, record in result.records.items() if "COPY" in record}
    assert copies == {"from_her": ("mother", "karyotype"), "father_has_it_too": ("mother", "karyotype"), "new_on_X": ("mother", "karyotype"), "on_Y": ("father", "karyotype"), "new_on_Y": ("father", "karyotype"),
                      "shared_region": ("mother", "genotypes"), "shared_from_him": ("father", "genotypes")}
    assert result.records["in_mitochondria"]["MOTHER_SHARE"] == "0.07"
    # On chrX, the 20 reads of the mother decide alone, and on chrY the 10 of the father.
    assert [(row["id"], row["mother_chance_missed"], row["father_chance_missed"]) for row in result.new] == [
        ("new_on_X", "9.5e-07", "."), ("new_on_1", "1.5e-05", "1.5e-05"), ("new_on_Y", ".", "0.00098"), ("only_child", ".", "."), ("on_some_reads", "9.5e-07", ".")]


CASES = {"XX": ("chrX", {}), "XXX": ("chrX", {}), "XXY": ("chrX", {}), "trisomy": ("chr2", {"chr2": 3}), "two": ("chr2", {}), "unclear": ("chr2", {"chr2": None})}


@pytest.mark.parametrize("case", CASES)
def test_the_copy_is_named_only_if_each_parent_gave_one(compare, case):
    """With three copies, or two from the mother, two variants of the mother can be on different copies. The same value would then hide that both copies are broken."""
    contig, copies = CASES[case]
    family = Family(case if case.startswith("X") else "XX", copies)
    family.passed_on("first", contig, 15_000, "m1")
    family.passed_on("second", contig, 15_800, "m1")
    family.passed_on("third", contig, 16_200, "f1")
    family.add("phased", contig, 17_000, "cm")
    _, found = compare(family)
    result = found["F1"]
    assert [says[0] for says in result.says().values()] == ["mother", "mother", "father", "new"]
    named = {"first": "mother", "second": "mother", "third": "father", "phased": "mother"}
    assert result.of("COPY") == (named if case in ("XX", "two") else dict.fromkeys(named))


@pytest.mark.parametrize("written", [symbolic("DUP", 2000, 4000), {"DUPLICATED": "2000,4000"}], ids=["by its ends", "as an insertion"])
def test_no_copy_is_named_beside_a_duplication_or_in_a_part_from_one_parent(compare, written):
    family = Family()
    for number, place in enumerate((2200, 12_200, 22_200, 32_200)):
        family.passed_on(f"mother_{number}", "chr1", place, "m1")
        family.passed_on(f"father_{number}", "chr1", place + 400, "f1")
    # The reads show one duplication, and the depth another one, with ends that are only roughly known.
    family.passed_on("doubled", "chr1", 4001, "m1", "", GENOME["chr1"][1999:4000], **written, tier="check")
    family.passed_on("behind", "chr1", 4001, "f1")
    for name in ("mother_0", "father_0"):
        family.say("child", name, IN_DUPLICATION="doubled")
    family.lines.append(("child", ["chr1", 13_000, "depth", "N", "<DUP>", ".", "check", "SVTYPE=DUP;END=18000;SVLEN=5000;CLASS=copy_number;EXPECTED_COPIES=2;ZYGOSITY=unknown", "GT:GQ:PS", "./.:.:."]))
    segment = {"chromosome": "chr1", "start": 21_000, "end": 31_000, "missing": "father", "kind": "one_parent", "informative": 40, "not_shared": 20}
    _, found = compare(family, {"F1": {"segments": [segment]}})
    result = found["F1"]
    assert result.of("COPY") == {"mother_0": None, "father_0": None, "doubled": "mother", "behind": None, "mother_1": None, "father_1": None, "depth": None, "mother_2": None, "father_2": None, "mother_3": "mother", "father_3": "father"}
    assert result.of("SEGMENT", "mother_2", "father_2", "mother_3") == {"mother_2": "segment_1", "father_2": "segment_1", "mother_3": None}
    part, = result.family["segments"]
    assert (part["id"], part["missing"], part["share_of_chromosome"]) == ("segment_1", "father", 0.167) and "from the mother" in part["text"]


def test_which_copy_a_deletion_left(compare):
    """The deletion is new, so no genotype says where it is. The variants inside of it are all from one parent."""
    family = Family()
    family.add("lost", "chr2", 5001, "cf", GENOME["chr2"][5000:9000], **symbolic("DEL", 5001, 9000))
    for number, place in enumerate((6200, 7000)):
        family.add(f"left_{number}", "chr2", place, "m1 cm")
        family.say("child", f"left_{number}", call="1/1:40:.", ZYGOSITY="hemizygous", IN_DELETION="lost")
    # Every copy of the father has it, and the child does not.
    family.add("gone", "chr2", 7800, "f1 f2")
    # The father has a deletion that he passed on. The child seems to have two copies of what it got from its mother.
    family.passed_on("his_deletion", "chr2", 15_001, "f1", GENOME["chr2"][15_000:17_000], **symbolic("DEL", 15_001, 17_000))
    family.add("inside_his", "chr2", 16_200, "m1 cm")
    family.say("child", "inside_his", call="1/1:40:.", ZYGOSITY="homozygous")
    _, found = compare(family)
    result = found["F1"]
    lost = result.records["lost"]
    assert (lost["ORIGIN"], lost["COPY"], lost["COPY_BY"], lost["COPY_VOTES"]) == ("new", "father", "inside", "3,0")
    assert result.says("left_0", "left_1") == dict.fromkeys(("left_0", "left_1"), ("mother", "some_copies", "absent"))
    assert (result.records["his_deletion"]["COPY"], result.records["his_deletion"]["COPY_BY"]) == ("father", "genotypes")
    half = result.records["inside_his"]
    assert (half["ORIGIN"], half["PARENT_NOTES"], half["COPY"] if "COPY" in half else None) == ("half_explained", "father/deletion", None)


def depth(name, contig, start, end, kind="DEL"):
    return [contig, start, name, "N", f"<{kind}>", ".", "check", f"SVTYPE={kind};END={end};SVLEN={start - end if kind == 'DEL' else end - start};CLASS=copy_number;EXPECTED_COPIES=2;ZYGOSITY=unknown", "GT:GQ:PS", "./.:.:."]


def test_copy_number_variants_have_no_reads(compare):
    family = Family()
    family.lines += [("child", depth("in_father", "chr2", 2000, 12_000)), ("father", depth("his", "chr2", 3000, 13_000)),
                     ("child", depth("other_type", "chr2", 15_000, 20_000)), ("father", depth("more", "chr2", 15_000, 20_000, "DUP")),
                     ("child", depth("smaller", "chr2", 22_000, 26_000)), ("mother", depth("large", "chr2", 21_000, 35_000)),
                     ("child", depth("nobody_judged", "chr1", 2000, 12_000))]
    family.unanswered += [("mother", "chr1", 0, 11_000, "copy_number", "not_judged", "spectre", "Too few reads")]
    _, found = compare(family)
    result = found["F1"]
    assert result.says() == {"in_father": ("father", "absent", "has"), "other_type": ("new", "absent", "absent"), "smaller": ("new", "absent", "absent"), "nobody_judged": ("not_known", "not_known", "absent")}
    assert result.of("PARENT_NOTES") == {"in_father": "father/similar,father/check", "other_type": None, "smaller": None, "nobody_judged": "mother/not_judged"}
    assert {*result.of("MOTHER_READS").values()} == {None} and {row["mother_reads_with"] for row in result.new} == {"."}


def test_the_joint_call_adds_what_nobody_else_saw(compare, runtime_image, tmp_path):
    family, bases = Family(), GENOME["chr2"]
    family.add("known", "chr2", 5001, "cm", bases[5000:5300])
    family.add("weak_in_mother", "chr2", 12_001, "cm", bases[12_000:12_300])
    joint = joint_calls(runtime_image("gwflow-ont-inheritance"), tmp_path, ("S1", "S2", "S3"),
                        ("j1", "chr2", 5000, "DEL", -310, ("0/1", 10, 9), ("0/0", 21, 0), ("./.", 0, 0)),
                        ("j2", "chr2", 12_000, "DEL", -300, ("0/1", 10, 9), ("0/0", 19, 2), ("0/0", 20, 0)),
                        ("j3", "chr2", 20_000, "INS", 310, ("0/1", 16, 2), ("0/1", 9, 9), ("0/0", 20, 0)),
                        ("only_mother", "chr2", 30_000, "DEL", -3000, ("0/0", 20, 0), ("0/1", 9, 9), ("0/0", 20, 0)))
    _, found = compare(family, files=joint)
    result = found["F1"]
    # Sniffles2 writes no read of a person without a candidate. This is no proof, so only its reads that show the variant count.
    assert result.says() == {"known": ("new", "absent", "absent"), "weak_in_mother": ("maybe_parent", "reads", "absent")}
    assert (result.records["weak_in_mother"]["MOTHER_READS"], result.records["weak_in_mother"]["PARENT_NOTES"]) == ("2,19,0", "mother/joint")
    assert result.of("JOINT") == {"known": "j1", "weak_in_mother": "j2"} and result.records["known"]["MOTHER_READS"] != "0,21,0"
    assert [(row["id"], row["records"], row["child_reads_with"], row["mother_genotype"], row["mother_reads_with"], row["father_reads_without"]) for row in result.joint] == [
        ("j1", "known", "9", "0/0", "0", "0"), ("j2", "weak_in_mother", "9", "0/0", "2", "20"), ("j3", ".", "2", "0/1", "9", "20")]


REPEAT = {"module": "repeats", "loci": [
    {"name": "HTT", "state": "finding", "regions": [{"chromosome": "chr1", "start": 1, "end": 2}], "findings": [{"id": "repeats/HTT/1", "records": []}, {"id": "repeats/HTT/2", "records": ["x"]}]},
    {"name": "FMR1", "state": "finding", "regions": [{"chromosome": "chrX", "start": 15_000, "end": 15_100}], "findings": [{"id": "repeats/FMR1/1", "records": []}]},
    {"name": "AR", "state": "not_assessed", "regions": [{"chromosome": "chrX", "start": 16_000, "end": 16_100}], "findings": None}]}


def test_one_parent_a_question_of_the_laboratory_and_no_parent(compare):
    family = Family("XY")
    for number in range(4):
        family.passed_on(f"mother_{number}", "chr1", 2200 + 800 * number, "m1 m2")
        family.passed_on(f"father_{number}", "chr1", 2600 + 800 * number, "f1")
    family.passed_on("one_of_two", "chr1", 7000, "m1")
    family.add("new_on_X", "chrX", 17_000, "cm")
    family.modules = {"child": [REPEAT], "mother": [{"module": "repeats", "loci": [REPEAT["loci"][0] | {"state": "no_finding", "findings": []}, REPEAT["loci"][1]]}]}
    segment = {"chromosome": "chr2", "start": 0, "end": 30_000, "missing": "mother", "kind": "missing_copy", "informative": 40, "not_shared": 20}
    run, found = compare(family, {
        "both": {}, "not_checked": {"outcome": "not_checked"}, "does_not_fit": {"outcome": "does_not_fit", "segments": [segment]},
        "mother_alone": {"parents": BOTH | {"father": {"cause": "stopped"}}}, "nobody": {"parents": {"mother": {"cause": "closed"}, "father": {"cause": "not_listed"}}}})

    alone = found["mother_alone"]
    assert alone.says("mother_0", "father_0", "one_of_two", "new_on_X") == {
        "mother_0": ("mother", "every_copy", "not_compared"), "father_0": ("not_known", "absent", "not_compared"), "one_of_two": ("inherited", "some_copies", "not_compared"),
        "new_on_X": ("new", "absent", "not_compared")}
    # With one parent, the variants that she lacks or has on every copy still show which copy is hers.
    assert [alone.of(field, "father_0", "one_of_two") for field in ("COPY", "COPY_BY")] == [{"father_0": "father", "one_of_two": "mother"}, {"father_0": "phase", "one_of_two": "phase"}]
    assert alone.family["parents"][1] == {"parent": "father", "compared": False, "reason": {"cause": "stopped", "text": "A quality gate stopped the sample of the father, so it was not compared."}, "consent": None}
    assert any("Only one parent" in text for text in alone.family["limitations"])
    assert found["both"].family["findings"] == [{"finding": "repeats/HTT/1", "mother": "no_finding", "father": "not_assessed"}, {"finding": "repeats/FMR1/1", "mother": "finding", "father": "no_copy"}]

    hidden = found["does_not_fit"]
    assert hidden.family["state"] == "withheld" and hidden.family["segments"] == hidden.family["findings"] == hidden.new == hidden.joint == []
    assert {*hidden.says().values()} == {("not_known", "not_compared", "not_compared")} and all(len(record) == 3 for record in hidden.records.values())
    assert [parent | {"parent": None} for parent in hidden.family["parents"]] == [{"parent": None, "compared": False, "reason": None, "consent": None}] * 2
    assert not any("fit" in text or "belong" in text for text in [hidden.family["text"], *hidden.family["limitations"]])

    # One sentence more, and nothing else.
    sure, unsure = found["both"].family, found["not_checked"].family
    assert unsure == sure | {"limitations": [*sure["limitations"], "The pipeline could not check whether these samples belong together."]}

    nobody = run.results / "nobody"
    assert {path.name for path in nobody.iterdir()} == {"family.json", "versions.json"} and found["nobody"].family["state"] == "not_compared"
    assert [parent["reason"]["cause"] for parent in found["nobody"].family["parents"]] == ["closed", "not_listed"]

    # No name of a file, no state of a job, and no message says which family it was.
    logs = "".join(path.read_text() for path in run.path.rglob("*") if path.is_file() and path.suffix in (".stdout", ".stderr", ".log") and path.name != "workers.log")
    # The names of the cases are in the first lines. The other lines are of Apptainer, and of micromamba, whose jobs wait for each other.
    said = [line for line in logs.splitlines() if not line.startswith("Task inheritance__")]
    assert not [line for line in said if re.search("mother|father|parent|child|family|fit|belong|check|closed|stopped|listed|withheld|consent|sample|chr", line, re.IGNORECASE)], said
    assert [*sorted(path.name for path in (run.results / "both").iterdir())] == [*sorted(path.name for path in (run.results / "does_not_fit").iterdir())]


def test_the_haplotype_of_the_reads_where_the_callset_has_no_phase(compare):
    """LongPhase phases no variant with an unknown genotype, but it still says from which copy each read is."""
    family = Family()
    for number in range(3):
        family.passed_on(f"mother_{number}", "chr2", 3000 + 800 * number, "m1")
        family.passed_on(f"father_{number}", "chr2", 3400 + 800 * number, "f1")
    bases = GENOME["chr2"]
    family.add("unphased", "chr2", 5801, "cf", bases[5800:5900], **symbolic("DEL", 5801, 5900), call="0/1:40:.")
    family.passed_on("in_both", "chr2", 7000, "m1 f2")
    family.say("child", "in_both", call="0/1:40:.")
    family.add("wrong_block", "chr2", 7800, "cf")
    family.say("child", "wrong_block", call="0|1:40:9999")
    _, found = compare(family)
    result = found["F1"]
    names = "unphased", "in_both", "wrong_block"
    assert [result.of(field, *names) for field in ("COPY", "COPY_BY", "COPY_VOTES")] == [
        {"unphased": "father", "in_both": "mother", "wrong_block": None}, {"unphased": "reads", "in_both": "reads", "wrong_block": None}, {"unphased": "5,0", "in_both": "5,0", "wrong_block": None}]


def test_neighbors_that_disagree_name_no_copy(compare):
    """After a wrong switch of the phase, the variants on both sides say the opposite."""
    family = Family()
    for number, (parent, side) in enumerate([("m1", "1|0")] * 3 + [("m1", "0|1")] * 3):
        family.passed_on(f"v{number}", "chr2", 3000 + 400 * number, parent)
        family.say("child", f"v{number}", call=f"{side}:40:1000")
    family.add("between", "chr2", 4100, "cm")
    _, found = compare(family)
    assert "COPY" not in found["F1"].records["between"]


def test_a_damaged_file_fails_the_job_without_a_word_about_the_family(compare, tmp_path):
    family = Family()
    for number in range(200):
        family.passed_on(f"v{number}", "chr1", 2000 + 100 * number, "m1")
    for contig in ("chr1", "chr2", "chrX"):  # So that the Task reads the whole alignment.
        for place in range(3050, 38_000, 3000):
            family.add(f"new_{contig}_{place}", contig, place, "cm")
    compare(family)
    content = bytearray((tmp_path / "mother/calls.vcf.gz").read_bytes())
    content[len(content) // 2:len(content) // 2 + 100] = bytes(100)
    alignment = (tmp_path / "father/alignment.bam").read_bytes()
    for case, name, damaged in (("middle", "mother/calls.vcf.gz", bytes(content)), ("end", "mother/calls.vcf.gz", bytes(content[:-28])),
                                ("short", "father/alignment.bam", alignment[:len(alignment) // 2]), ("block", "father/alignment.bam", synthetic_svs.damaged(tmp_path / "father/alignment.bam"))):
        with pytest.raises(AssertionError) as failure:
            compare(family, files={name: damaged})
            pytest.fail(f"Nothing failed for {case}")
        message = str(failure.value)
        assert "mother" not in message.lower() and "father" not in message.lower() and "Traceback" not in message
        assert "A compressed file" in message or "A file could not be read. The messages are in inherit.log in the work directory of this job." in message


def test_a_parent_without_a_call_can_still_have_given_a_large_variant(compare):
    """The mother was called with it. But the reads of the father show it too, so nobody knows from whom it is."""
    family, bases = Family(), GENOME["chr2"]
    family.add("in_both", "chr2", 5001, "m1 f1 cm", bases[5000:5300])
    family.say("father", "in_both", call=None)
    _, found = compare(family)
    assert found["F1"].says() == {"in_both": ("inherited", "some_copies", "reads")}


@pytest.mark.parametrize("father", [{"cause": "closed"}, {"cause": "died"}, {"secondary_findings": None}, {"secondary_findings": True, "cause": "closed"}, None],
                         ids=["compared but closed", "unknown cause", "no answer", "both", "missing"])
def test_a_wrong_file_about_the_parents_is_refused(compare, father):
    with pytest.raises(AssertionError) as failure:
        compare(Family(), {"F1": {"compared": ["mother", "father"], "parents": BOTH | {"father": father}}})
    assert "The file about the parents is not what this Task expects" in str(failure.value)
