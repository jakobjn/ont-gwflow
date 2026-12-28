"""What two callers say together about each small variant, and what becomes of every call. Aardvark is the real program.

The expected results are worked out by hand from the callsets in the tests, and not from what the program returned.
"""

import gzip
import json
import subprocess
import tomllib
from importlib.resources import files as package_files
from pathlib import Path

import pytest
from in_image import in_image
from small_callsets import GENOME, at, compress, deletion, files, insertion, reference, small, snv, sv, symbolic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
RESULTS = "S1/A3/merge"


def text(path):
    return gzip.decompress(path.read_bytes()).decode()


def info(record):
    return dict(field.partition("=")[::2] for field in record[7].split(";"))


def said(record):
    """The place and the change, the callers, and what the comparison said."""
    fields = info(record)
    return record[0], int(record[1]), change(record[3], record[4]), fields["CALLERS"], fields["MERGE"]


def change(ref, alt):
    longer = len(alt) - len(ref)
    return alt if alt[0] in "<[]" or not longer else f"{longer:+d}"


def sample(record):
    return dict(zip(record[8].split(":"), record[9].split(":")))


class Merged:
    """The results of one Task."""

    def __init__(self, directory):
        self.records = [line.split("\t") for line in text(directory / "merged.vcf.gz").splitlines() if not line.startswith("#")]
        self.mosaic = [line.split("\t") for line in text(directory / "mosaic.vcf.gz").splitlines() if not line.startswith("#")]
        names, *rows = text(directory / "calls.tsv.gz").splitlines()
        self.rows = [dict(zip(names.split("\t"), row.split("\t"), strict=True)) for row in rows]

    @property
    def said(self):
        return [said(record) for record in self.records]

    def became(self, callset):
        """The status of each call of a callset, and the place of the records that stand for it."""
        places = {record[2]: int(record[1]) for record in self.records + self.mosaic}
        return sorted((int(row["position"]), row["status"], *(places[name] for name in row["record"].split(",") if name != "."))
                      for row in self.rows if row["callset"] == callset)


def check_that_no_call_is_lost(inputs, merged):
    """Count the calls in the input here again, and compare them with the table. Every record has a call that it comes from."""
    for callset in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus"):
        records = [line.split("\t") for line in inputs[f"{callset}.vcf"].splitlines() if not line.startswith("#")]
        alleles = sorted((record[0], record[1]) for record in records for _ in record[4].split(","))
        assert sorted((row["contig"], row["position"]) for row in merged.rows if row["callset"] == callset) == alleles, callset
    names = [record[2] for record in merged.records + merged.mosaic]
    assert len(set(names)) == len(names)
    assert {name for row in merged.rows for name in row["record"].split(",")} - {"."} == set(names)


@pytest.fixture
def start(run_directory, runtime_image):
    """Run the example with other callsets, which are empty if the test does not name them."""
    def start(replace=None, **calls):
        inputs = files(**calls)
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": start.image}, files=compress(start.image, inputs) | (replace or {}))
        run.inputs = inputs
        run.run()
        return run
    start.image = runtime_image("gwflow-ont-aardvark")
    return start


@pytest.fixture
def merge(start):
    def merge(replace=None, **calls):
        run = start(replace, **calls)
        run.wait()
        merged = Merged(run.results / RESULTS)
        check_that_no_call_is_lost(run.inputs, merged)
        return merged
    return merge


def test_calls_of_both_callers_or_of_one(merge):
    merged = merge(
        deepvariant=[small("deepvariant", snv(500)), small("deepvariant", snv(1000), quality=41),
                     # DeepVariant looked at these places, and decided for the reference, or could not decide.
                     small("deepvariant", snv(1500), "0/0", "RefCall"), small("deepvariant", snv(1700), "./.", "NoCall")],
        longcalld=[small("longcalld", snv(500), "0|1"), small("longcalld", snv(1500), "1|0", quality=60)],
    )
    assert merged.said == [("chr1", 500, snv(500)[3], "deepvariant,longcalld", "agree"), ("chr1", 1000, snv(1000)[3], "deepvariant", "one_caller"),
                           ("chr1", 1500, snv(1500)[3], "longcalld", "one_caller")]
    # Quality, depth, and the reads of each allele come from the caller, because Aardvark does not keep them.
    assert [record[5] for record in merged.records] == ["50", "41", "60"]
    assert [sample(record) for record in merged.records] == [{"GT": "0/1", "GQ": "33", "DP": "20", "AD": "10,10"}] * 3
    assert [info(record)["GENOTYPES"] for record in merged.records] == [
        "deepvariant:0/1,longcalld:0|1", "deepvariant:0/1", "longcalld:1|0,deepvariant:0/0:RefCall"]
    assert merged.became("deepvariant") == [(500, "kept", 500), (1000, "kept", 1000), (1500, "not_a_call"), (1700, "not_a_call")]
    assert merged.became("longcalld") == [(500, "same_allele", 500), (1500, "kept", 1500)]


def test_a_conflict_marks_every_call_near_it(merge):
    """The region from 2000 to 2090 has a genotype that differs, and a call that both have. 50 bases after its end, a new region starts."""
    merged = merge(
        deepvariant=[small("deepvariant", snv(2000)), small("deepvariant", snv(2040)), small("deepvariant", snv(2140))],
        longcalld=[small("longcalld", snv(2000), "1|1"), small("longcalld", snv(2040), "0|1"), small("longcalld", snv(2089), "0|1"),
                   small("longcalld", snv(2140), "0|1")],
    )
    both = "deepvariant,longcalld"
    assert merged.said == [("chr1", 2000, snv(2000)[3], both, "conflict"), ("chr1", 2040, snv(2040)[3], both, "conflict"),
                           ("chr1", 2089, snv(2089)[3], "longcalld", "conflict"), ("chr1", 2140, snv(2140)[3], both, "agree")]
    first, second, third, next_region = merged.records
    assert info(first)["REGION"] == info(second)["REGION"] == info(third)["REGION"] != info(next_region)["REGION"]
    assert info(first)["GENOTYPES"] == "deepvariant:0/1,longcalld:1|1" and sample(first)["GT"] == "0/1"


def test_the_same_sequence_in_another_form(merge):
    """Two changes next to each other are one change of two bases, and two alleles of one record are two records.

    Aardvark reads a missing allele as the reference. In the repeat, the first and the last copy of CAG give the same sequence.
    """
    pair = ("chr1", 2500, at("chr1", 2500, 2), snv(2500)[3] + snv(2501)[3])
    two_alleles = ("chr1", 3500, at("chr1", 3500, 3), f"{at('chr1', 3500)},{at('chr1', 3500, 2)}")
    merged = merge(
        deepvariant=[small("deepvariant", snv(2500)), small("deepvariant", snv(2501)), small("deepvariant", snv(3000)),
                     small("deepvariant", two_alleles, "1/2"), small("deepvariant", deletion(5000, 3))],
        longcalld=[small("longcalld", pair, "0|1"), small("longcalld", snv(3000), ".|1"), small("longcalld", deletion(3500, 2), "0|1"),
                   small("longcalld", deletion(3501, 1), "1|0"), small("longcalld", deletion(5057, 3), "0|1")],
    )
    assert {call[3:] for call in merged.said} == {("deepvariant,longcalld", "agree")}
    assert [(call[1], call[2]) for call in merged.said] == [(2500, snv(2500)[3]), (2501, snv(2501)[3]), (3000, snv(3000)[3]), (3500, "-2"), (3501, "-1"),
                                                            (5000, "-3")]
    # The other half of the two alleles is not the reference. Each allele has its own reads.
    assert [(sample(record)["GT"], sample(record)["AD"]) for record in merged.records[2:5]] == [("0/1", "10,10"), ("./1", "3,10"), ("./1", "3,7")]
    assert [info(record)["STRATUM"] for record in merged.records] == ["elsewhere"] * 5 + ["tandem_repeats"]
    assert merged.became("longcalld") == [(2500, "same_sequence", 2500, 2501), (3000, "same_allele", 3000), (3500, "same_allele", 3500),
                                          (3501, "same_allele", 3501), (5057, "same_allele", 5000)]


def test_a_variant_over_the_edge_of_a_stratum_stays(merge):
    """Aardvark leaves out a variant that is not inside one region. The repeat starts at 5510, in this deletion."""
    calls = [deletion(5501, 20), snv(5480)]
    merged = merge(deepvariant=[small("deepvariant", place) for place in calls], longcalld=[small("longcalld", place) for place in calls])
    assert [(call[1], call[4]) for call in merged.said] == [(5480, "agree"), (5501, "agree")]
    assert {info(record)["STRATUM"] for record in merged.records} == {"tandem_repeats"}


def test_alleles_that_nobody_called(merge):
    """An asterisk stands for a deletion that another record has. Of three alleles, this person has the first and the third."""
    reference = at("chr1", 6000)
    others = [base for base in "ACGT" if base != reference]
    merged = merge(deepvariant=[small("deepvariant", ("chr1", 6000, reference, ",".join(others)), "1/3"),
                                small("deepvariant", ("chr1", 6100, at("chr1", 6100), snv(6100)[3] + ",*"), "1/2")])
    assert [(call[1], call[2]) for call in merged.said] == [(6000, others[0]), (6000, others[2]), (6100, snv(6100)[3])]
    assert [sample(record)["GT"] for record in merged.records] == ["./1"] * 3
    assert sorted(merged.became("deepvariant")) == [(6000, "kept", 6000), (6000, "kept", 6000), (6000, "not_a_call"), (6100, "kept", 6100),
                                                    (6100, "spanning_deletion")]


def test_two_alleles_of_one_genotype_are_on_different_copies(merge):
    """Later steps see two records of `./1` without a phase, and cannot know it anymore."""
    def two_changes(position, contig="chr1"):
        return contig, position, at(contig, position), ",".join(base for base in "ACGT" if base != at(contig, position))[:3]

    two_deletions = "chr1", 11001, at("chr1", 11001, 61), f"{at('chr1', 11001)},{at('chr1', 11001, 59)}"  # Of 60 bases, and of 2
    merged = merge(
        deepvariant=[small("deepvariant", two_changes(1000), "1/2"), small("deepvariant", two_changes(2000), "1/2"), small("deepvariant", two_deletions, "1/2"),
                     small("deepvariant", snv(3000)), small("deepvariant", snv(3010)), small("deepvariant", two_changes(1500, "chrX"), "1/2")],
        longcalld=[small("longcalld", two_changes(1000), "1|2")], consensus=[sv("sv1", deletion(11001, 60), sniffles2="s1")])
    names = {(record[0], int(record[1]), change(record[3], record[4])): record[2] for record in merged.records}
    beside = {}
    for record in merged.records:
        beside.setdefault(int(record[1]), []).append([other for other, name in names.items() if name in info(record).get("OTHER_COPY", "").split(",")])
    first, second = ([place for place in names if place[1] == position] for position in (1000, 2000))
    assert beside[1000] == [[first[1]], [first[0]]] and beside[2000] == [[second[1]], [second[0]]] and beside[3000] == beside[3010] == [[]]
    assert [(change(record[3], record[4]), info(record).get("OTHER_COPY") == names["chr1", place, longer]) for record, (place, longer) in zip(
        [record for record in merged.records if 11_000 < int(record[1]) < 11_100], ((11059, "-2"), (11001, "-60")), strict=True)] == [("-60", True), ("-2", True)]
    # A chromosome with one copy has no other one.
    assert all(beside[1500])
    alone = merge(deepvariant=[small("deepvariant", two_changes(1500, "chrX"), "1/2")], karyotype="XY")
    assert len(alone.records) == 2 and not [record for record in alone.records if "OTHER_COPY" in record[7]]


def test_calls_that_exclude_each_other_are_a_conflict_even_if_both_callers_have_them(merge):
    """A change inside a deletion that both copies have cannot be. Aardvark finds no sequence for it, not even the same one twice."""
    calls = [(deletion(7000, 10), "1/1"), (snv(7005), "0/1")]
    merged = merge(deepvariant=[small("deepvariant", *call) for call in calls], longcalld=[small("longcalld", *call) for call in calls])
    assert [call[3:] for call in merged.said] == [("deepvariant,longcalld", "conflict")] * 2


def test_mosaic_calls_stay_apart_as_they_are(merge):
    """They change nothing about the calls next to them. Where the other caller has the same change, its record says so."""
    mosaic, structural = small("longcalld", snv(4000), "0|1", "MOSAIC"), small("longcalld", deletion(9000, 70), "0|1", "MOSAIC")
    merged = merge(
        deepvariant=[small("deepvariant", snv(4010)), small("deepvariant", snv(8000))],
        longcalld=[small("longcalld", snv(4010), "0|1")],
        longcalld_mosaic=[mosaic, small("longcalld", snv(8000), "0|1", "MOSAIC"), structural],
    )
    assert [call[1:] for call in merged.said] == [(4010, snv(4010)[3], "deepvariant,longcalld", "agree"), (8000, snv(8000)[3], "deepvariant", "one_caller")]
    assert info(merged.records[1])["GENOTYPES"] == "deepvariant:0/1,longcalld:0|1:MOSAIC"
    assert [record[1] for record in merged.mosaic] == ["4000", "8000", "9000"]
    for record, original in ((merged.mosaic[0], mosaic), (merged.mosaic[2], structural)):
        original = original.split("\t")
        assert record[:2] + record[3:7] + record[8:] == original[:2] + original[3:7] + original[8:]
        assert record[7] == original[7] + ";CALLERS=longcalld;MERGE=mosaic"
    assert merged.became("longcalld_mosaic") == [(4000, "mosaic", 4000), (8000, "mosaic", 8000), (9000, "mosaic", 9000)]


def test_one_copy_of_chrx(merge):
    """DeepVariant can only write 1/1 there. Below about 70% of the reads it writes no call, and that is no contradiction either."""
    calls = dict(
        deepvariant=[small("deepvariant", snv(500, "chrX"), "1/1"), small("deepvariant", snv(2000, "chrX"), "1/1"),
                     small("deepvariant", snv(3000, "chrX"), "./.", "NoCall")],
        longcalld=[small("longcalld", snv(500, "chrX"), "0|1"), small("longcalld", snv(2000, "chrX"), "0|1"), small("longcalld", snv(3000, "chrX"), "0|1")],
    )
    genotypes = {}
    for sexes in ("XY", "XX"):
        merged = merge(**calls, karyotype=sexes)
        genotypes[sexes] = [(call[1], call[4], sample(record)["GT"]) for call, record in zip(merged.said, merged.records)]
    # chrX has two copies in the pseudoautosomal region, up to 1000, also in a man.
    assert genotypes["XY"] == [(500, "conflict", "1/1"), (2000, "agree", "1"), (3000, "one_caller", "0/1")]
    assert genotypes["XX"] == [(500, "conflict", "1/1"), (2000, "conflict", "1/1"), (3000, "one_caller", "0/1")]


def test_nothing_is_assumed_without_a_clear_karyotype(merge):
    unclear = {"schema_version": 1, "karyotype": "not_confident", "sex_chromosomes": "not_confident", "reason": "depth", "autosome_depth": 4.0, "chromosomes": []}
    merged = merge({"karyotype.json": unclear}, deepvariant=[small("deepvariant", snv(2000, "chrX"), "1/1")],
                   longcalld=[small("longcalld", snv(2000, "chrX"), "0|1")])
    assert [(call[1], call[4]) for call in merged.said] == [(2000, "conflict")]


def test_a_caller_without_a_call_on_a_chromosome(merge):
    merged = merge(deepvariant=[small("deepvariant", snv(100, "chr2")), small("deepvariant", snv(700))], longcalld=[small("longcalld", snv(700))])
    assert [(call[0], call[1], call[4]) for call in merged.said] == [("chr1", 700, "agree"), ("chr2", 100, "one_caller")]
    assert merge().records == []


def names(record, key):
    return info(record).get(key, "").split(",")


def test_an_event_near_the_length_limit_comes_out_once(merge):
    """Sniffles2 has a deletion of 52 bases, and DeepVariant has 49 of them. Nobody has the same sequence, so the event is not confirmed."""
    merged = merge(deepvariant=[small("deepvariant", deletion(10001, 49)), small("deepvariant", snv(10200))],
                   consensus=[sv("sv1", deletion(10000, 52), sniffles2="s1")])
    assert merged.said == [("chr1", 10000, "-52", "sniffles2", "conflict"), ("chr1", 10200, snv(10200)[3], "deepvariant", "one_caller")]
    assert names(merged.records[0], "OTHER") == ["deepvariant:chr1_10001_DEL_49"]
    assert merged.became("deepvariant") == [(10001, "same_event", 10000), (10200, "kept", 10200)]
    assert merged.became("consensus") == [(10000, "kept", 10000)]


def test_what_both_small_variant_callers_agree_on_describes_the_event(merge):
    merged = merge(deepvariant=[small("deepvariant", deletion(10001, 49))], longcalld=[small("longcalld", deletion(10001, 49), "0|1")],
                   consensus=[sv("sv1", deletion(10000, 52), sniffles2="s1", svpg="p1")])
    assert merged.said == [("chr1", 10001, "-49", "deepvariant,longcalld", "conflict")]
    assert names(merged.records[0], "OTHER") == ["sniffles2:chr1_10000_DEL_52", "svpg:chr1_10000_DEL_52"]
    assert merged.became("consensus") == [(10000, "same_event", 10001)]
    assert merged.became("longcalld") == [(10001, "same_allele", 10001)]


def test_the_same_event_in_both_callsets_confirms_it(merge):
    """DeepVariant has the first deletion as it is, and the insertion of 60 bases as two of 30 on both copies."""
    inserted = "ACGGTCATTGCAGGCTTAACCGTATGCCAT" + "GGATCCTTAGCAATCGGATTACCGTGACTA"
    merged = merge(
        deepvariant=[small("deepvariant", deletion(11001, 60)), small("deepvariant", insertion(12000, inserted[:30]), "1/1"),
                     small("deepvariant", ("chr1", 12001, at("chr1", 12001), inserted[30:] + at("chr1", 12001)), "1/1")],
        consensus=[sv("sv1", deletion(11001, 60), longcalld="chr1_11001_DEL_60"), sv("sv2", insertion(12000, inserted), "1|1", cutesv="c1")],
    )
    assert merged.said == [("chr1", 11001, "-60", "longcalld,deepvariant", "agree"), ("chr1", 12000, "+60", "cutesv,deepvariant", "agree")]
    assert [info(record)["GENOTYPES"] for record in merged.records] == ["kanpig:0/1,deepvariant:0/1", "kanpig:1|1,deepvariant:1/1,deepvariant:1/1"]
    assert [status for _, status, _ in merged.became("deepvariant")] == ["same_event"] * 3


def test_the_same_sequence_is_no_confirmation_if_the_genotypes_do_not_fit(merge):
    """Two insertions of 30 bases, each on one copy, can be on different copies. And one copy is not two."""
    inserted = "ACGGTCATTGCAGGCTTAACCGTATGCCAT" + "GGATCCTTAGCAATCGGATTACCGTGACTA"
    merged = merge(
        deepvariant=[small("deepvariant", deletion(11001, 60), "1/1"), small("deepvariant", insertion(12000, inserted[:30])),
                     small("deepvariant", ("chr1", 12001, at("chr1", 12001), inserted[30:] + at("chr1", 12001)))],
        consensus=[sv("sv1", deletion(11001, 60), sniffles2="s1"), sv("sv2", insertion(12000, inserted), cutesv="c1")],
    )
    assert [(call[1], call[4]) for call in merged.said] == [(11001, "conflict"), (12000, "conflict")]


def test_the_genotype_of_a_caller_stands_in_where_kanpig_has_none(merge):
    """Otherwise nobody could report the variant. What kanpig wrote stays visible, and its measures do not describe the genotype of another program."""
    inserted = "ACGGTCATTGCAGGCTTAACCGTATGCCAT" * 2
    merged = merge(
        deepvariant=[small("deepvariant", insertion(12000, inserted), "1/1")],
        longcalld_sv=[small("longcalld", place, genotype) for place, genotype in (
            (deletion(11001, 60), "1|0"), (deletion(13000, 70), "1|1"), (deletion(14000, 80), "1|1"), (deletion(2000, 60, "chrX"), "1|1"))],
        consensus=[
            sv("sv1", deletion(11001, 60), "./.", longcalld="chr1_11001_DEL_60"), sv("sv2", insertion(12000, inserted), "0/0", cutesv="c1"),
            sv("sv3", deletion(13000, 70), "0/0", longcalld="chr1_13000_DEL_70"), sv("sv4", deletion(14000, 80), "0/1", longcalld="chr1_14000_DEL_80"),
            sv("sv5", deletion(15000, 90), "./.", sniffles2="s1"), sv("sv6", deletion(2000, 60, "chrX"), "0", longcalld="chrX_2000_DEL_60")],
    )
    assert [(record[2], record[9], info(record)["GENOTYPES"]) for record in merged.records] == [
        ("sv1", "0/1:.:.:.:.:.", "kanpig:./.,longcalld:1|0"), ("sv2", "1/1:.:.:.:.:.", "kanpig:0/0,deepvariant:1/1"),
        ("sv3", "1/1:.:.:.:.:.", "kanpig:0/0,longcalld:1|1"), ("sv4", "0/1:40:50:.:20:9,11", "kanpig:0/1,longcalld:1|1"),
        ("sv5", "./.:40:50:.:20:9,11", "kanpig:./."), ("sv6", "1:.:.:.:.:.", "kanpig:0,longcalld:1|1")]


def test_other_events_near_a_structural_variant_stay_apart(merge):
    """A deletion 200 bases away, an insertion with another sequence, and one of half the length."""
    merged = merge(
        deepvariant=[small("deepvariant", deletion(25202, 52)), small("deepvariant", insertion(12000, "ACGGTCATTGCAGGCTTAACCGTATGCCAT" * 2)),
                     small("deepvariant", deletion(11001, 30))],
        consensus=[sv("sv1", deletion(25000, 52), sniffles2="s1"), sv("sv2", insertion(12000, "GGATCCTTAGCAATCGGATTACCGTGACTA" * 2), sniffles2="s2"),
                   sv("sv3", deletion(11001, 60), sniffles2="s3")],
    )
    assert sorted((call[1], call[2], call[4]) for call in merged.said) == [
        (11001, "-30", "one_caller"), (11001, "-60", "one_callset"), (12000, "+60", "one_caller"), (12000, "+60", "one_callset"),
        (25000, "-52", "one_callset"), (25202, "-52", "one_caller")]


def test_the_short_allele_next_to_a_long_one_is_a_small_variant(merge):
    """longcallD wrote 60 and 49 deleted bases in one record, one on each copy. The consensus has the long one, and says that the other is too short."""
    both = ("chr1", 11001, at("chr1", 11001, 61), f"{at('chr1', 11001)},{at('chr1', 11001)}{at('chr1', 11051, 11)}")
    calls = dict(longcalld_sv=[small("longcalld", both, "1|2")], too_short={(11001, 49)},
                 consensus=[sv("sv1", deletion(11001, 60), longcalld="chr1_11001_DEL_60")])
    merged = merge(**calls, deepvariant=[small("deepvariant", deletion(11001, 49))])
    # DeepVariant's deletion resembles the long one too, but it is the short one, on one copy as well.
    assert sorted(call[1:] for call in merged.said) == [(11001, "-49", "deepvariant,longcalld", "agree"), (11001, "-60", "longcalld", "one_callset")]
    assert sorted(merged.became("longcalld_sv")) == [(11001, "same_allele", 11001), (11001, "structural_variant")]


def test_long_and_symbolic_variants_are_not_compared(merge):
    """DeepVariant has the first deletion too, but a call of 10 kb or more is never compared."""
    breakend = ("chr1", 26500, at("chr1", 26500), f"{at('chr1', 26500)}[chr2:500[")
    calls = [sv("sv1", deletion(14000, 10000), sniffles2="s1"), sv("sv2", symbolic(24500, "INV"), "./.", "INV", 700, cutesv="c1"),
             sv("sv3", breakend, "./.", "BND", cutesv="c2")]
    merged = merge(deepvariant=[small("deepvariant", deletion(14000, 10000))], consensus=calls)
    assert [(call[1], call[4]) for call in merged.said] == [(14000, "one_caller"), (14000, "bypassed"), (24500, "bypassed"), (26500, "bypassed")]
    # They are carried along as they are, with only the fields of the merge added.
    for record, original in zip(merged.records[1:], calls):
        original = original.split("\t")
        assert record[:7] + record[8:] == original[:7] + original[8:] and record[7].startswith(original[7] + ";CALLERS=")


def test_the_leading_caller_of_a_stratum_describes_its_variants(merge):
    profile = (EXAMPLE / "profile.toml").read_text().replace('elsewhere_lead = "deepvariant"', 'elsewhere_lead = "longcalld"')
    calls = {caller: [small(caller, snv(500), quality=quality), small(caller, deletion(5000, 3), quality=quality)]
             for caller, quality in (("deepvariant", 11), ("longcalld", 22))}
    merged = merge({"profile.toml": profile}, **calls)
    assert [(record[1], record[5], info(record)["CALLERS"]) for record in merged.records] == [
        ("500", "22", "longcalld,deepvariant"), ("5000", "11", "deepvariant,longcalld")]


def test_the_job_fails_if_a_call_is_missing(start):
    """The index does not know the last record, so nothing finds it."""
    calls = [small("deepvariant", snv(500))]
    callset = compress(start.image, files(deepvariant=calls))["deepvariant.vcf.gz"]
    another = gzip.compress(f"{small('deepvariant', snv(100, 'chr2'))}\n".encode())
    run = start({"deepvariant.vcf.gz": callset[:-28] + another + callset[-28:]}, deepvariant=calls)
    assert "The numbers do not add up: not every record of the callset deepvariant was read" in failure(run)


def test_a_base_that_the_reference_leaves_open(merge):
    """GRCh38 has letters such as B, for C, G, or T. longcallD writes N for them, and a caller that copies the reference writes the letter."""
    chr1 = list(GENOME["chr1"])
    for position in (500, 1003, 1503, 2010):
        chr1[position - 1] = "B"
    genome = GENOME | {"chr1": "".join(chr1)}
    fasta = "".join(f">{name}\n{sequence}\n" for name, sequence in genome.items())
    changes = [("chr1", 500, "N", "G"), ("chr1", 1000, f"{at('chr1', 1000, 3)}N{at('chr1', 1004, 2)}", at("chr1", 1000))]
    long = "chr1", 1500, f"{at('chr1', 1500, 3)}B{at('chr1', 1504, 57)}", at("chr1", 1500)
    merged = merge({"genome.fa": fasta.encode()}, longcalld=[small("longcalld", change, "0|1") for change in changes],
                   deepvariant=[small("deepvariant", deletion(1505, 55)), small("deepvariant", snv(2000)), small("deepvariant", snv(2020))],
                   consensus=[sv("sv1", long, sniffles2="s1")])
    assert [record[1:2] + record[3:5] for record in merged.records if info(record)["CALLERS"] == "longcalld"] == [
        [str(position), ref, alt] for _, position, ref, alt in changes]
    assert merged.became("longcalld") == [(500, "kept", 500), (1000, "kept", 1000)]
    assert merged.became("consensus") == [(1500, "kept", 1500)]
    assert merged.became("deepvariant") == [(1505, "same_event", 1500), (2000, "kept", 2000), (2020, "kept", 2020)]


def failure(run):
    """The log of the job, which must not tell anything about the person."""
    with pytest.raises(AssertionError):
        run.wait()
    log = run.failure_logs().replace("merge__S1.A3", "")  # gwflow names the Task.
    assert not any(word in log for word in ("S1", "chr", "0/1", "1/1", "46,", "XY"))
    return log


@pytest.mark.parametrize(("callset", "text", "reason"), [
    ("deepvariant", lambda vcf: vcf.replace("FORMAT\tS1", "FORMAT\tS2"), "is not of this sample alone"),
    ("longcalld", lambda vcf: vcf.replace("chr2", "chr9"), "has a contig that the reference does not have"),
    ("longcalld", lambda vcf: vcf.replace("PASS", "MOSAIC"), "The callset longcalld has germline and mosaic variants mixed up"),
    ("longcalld_mosaic", lambda vcf: vcf, "The callset longcalld_mosaic has germline and mosaic variants mixed up"),
    ("longcalld", lambda vcf: vcf.replace(f"\t{snv(500)[2]}\t", "\tAACCGGTT\t"), "is not of this reference"),
])
def test_a_callset_that_does_not_fit_is_refused(start, callset, text, reason):
    caller = callset.partition("_")[0]
    calls = {callset: [small(caller, snv(500)), small(caller, snv(100, "chr2"))]}
    changed = compress(start.image, {f"{callset}.vcf": text(files(**calls)[f"{callset}.vcf"])})
    assert reason in failure(start(changed, **calls))


@pytest.mark.parametrize("summary", ["without the region", "with the region"])
def test_a_region_without_an_answer(runtime_image, tmp_path, summary):
    """Aardvark gives up on a region after five minutes. It then ends well, and the region is in none of its files, which a stand-in imitates here.

    Its source code says so. No small callset was found that takes that long.
    """
    image = runtime_image("gwflow-ont-aardvark")
    calls = dict(deepvariant=[small("deepvariant", snv(500)), small("deepvariant", deletion(10001, 49))], longcalld=[small("longcalld", snv(500))],
                 consensus=[sv("sv1", deletion(10000, 52), sniffles2="s1", longcalld="chr1_10000_DEL_52")])
    for name, content in (compress(image, files(**calls)) | {name: text.encode() for name, text in reference().items()}).items():
        (tmp_path / name).write_bytes(content)
    hide = "-e '/^merge_reason/!d'" if summary == "without the region" else ""
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin/aardvark").write_text(f"""#!/bin/bash
set -e
/opt/conda/envs/runtime/bin/aardvark "$@"
for file in */output/*regions.bed.gz; do [ ! -e "$file" ] || bgzip < /dev/null > "$file"; done
for file in */summary.tsv; do [ ! -e "$file" ] || sed -i -e '/^##/d' {hide} "$file"; done
for file in */debug/region_summary.tsv.gz; do [ ! -e "$file" ] || {{ zcat "$file" | grep ^region_id | bgzip > a.gz; mv a.gz "$file"; }}; done
""")
    (tmp_path / "bin/aardvark").chmod(0o755)
    (tmp_path / "merge.py").write_text(package_files("gwflow_ont_aardvark").joinpath("merge.py").read_text())
    options = json.dumps(tomllib.loads((EXAMPLE / "profile.toml").read_text())["merge"] | {"sample": "S1", "cores": 1})
    script = f"PATH=$PWD/bin:$PATH python -I merge.py '{options}' 2>&1"
    if summary == "with the region":
        with pytest.raises(subprocess.CalledProcessError) as error:
            in_image(image, tmp_path, script)
        assert "Aardvark did not compare the calls that it was given" in error.value.stdout
        return
    in_image(image, tmp_path, script)
    merged = Merged(tmp_path)
    assert merged.said == [("chr1", 500, snv(500)[3], "deepvariant,longcalld", "not_compared"),
                           ("chr1", 10000, "-52", "sniffles2,longcalld", "not_compared")]
    assert names(merged.records[1], "OTHER") == ["deepvariant:chr1_10001_DEL_49"]


def test_a_callset_that_was_cut_off_is_refused(start):
    """Without the last block, which marks the end, both the index and a count of the lines can look complete."""
    calls = {"longcalld": [small("longcalld", snv(500))]}
    cut = compress(start.image, files(**calls))["longcalld.vcf.gz"][:-28]
    assert "The callset longcalld is incomplete: it has no end marker" in failure(start({"longcalld.vcf.gz": cut}, **calls))
