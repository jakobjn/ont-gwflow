"""Which calls pass, what the read depth says about them, and what is listed for the conflict resolution. The expected results are worked out by hand."""

import gzip
from pathlib import Path

import pytest
from small_callsets import CONSENSUS_HEADER, LONGCALLD_HEADER, compress, deletion, insertion, small, snv, sv, symbolic, vcf

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
BOTH = "deepvariant,longcalld"
NEVER_LOOKED = "Not enough reads"


def with_fields(record, **fields):
    """A record of the callset that the merge writes."""
    columns = record.split("\t")
    added = [f"{key.upper()}={value}" for key, value in fields.items()]
    columns[7] = ";".join(added if columns[7] == "." else [columns[7], *added])
    return "\t".join(columns)


def merged_small(place, callers, merge, region="r1", **fields):
    record = with_fields(small("deepvariant", place, status="."), callers=callers, merge=merge, region=region, stratum="elsewhere", genotypes="deepvariant:0/1", **fields)
    contig, position, _, *rest = record.split("\t")
    return "\t".join([contig, position, f"v{position}", *rest])


def merged_sv(name, place, callers, merge="bypassed", modes=None, **fields):
    record = sv(name, place, **{caller: f"{caller}1" for caller in callers.split(",") if caller != "deepvariant"}, **fields)
    return with_fields(record, callers=callers, merge=merge, genotypes="kanpig:0/1")


def cnv(start, end, kind="DEL", chromosome="chr1"):
    return {"id": f"depth_{kind}_{chromosome}_{start}_{end}", "chromosome": chromosome, "start": start, "end": end, "type": kind, "callers": ["qdnaseq"],
            "calls": [{"caller": "qdnaseq", "start": start, "end": end, "copies": 1.04}]}


def cnv_callset(*cnvs, regions=(("chr1", 0, 32000, None),)):
    regions = [{"caller": "qdnaseq", "chromosome": name, "start": start, "end": end, "expected_copies": 2, "reason": reason} for name, start, end, reason in regions]
    return {"schema_version": 1, "error_mode": "read_depth", "not_assessed": [], "regions": regions, "cnvs": list(cnvs)}


def answers(graph):
    """What the graph says about each call: the number of copies, or why it says nothing."""
    rows = [f"{name}\tjudged\t{says}\t{1 if name.endswith('x') else 2}\t60\t30\t15" if type(says) is int else f"{name}\t{says}" + "\t." * 5 for name, says in graph.items()]
    return "\n".join(["record\tstatus\tcopies\tploidy\tquality\treads\tallele_reads", *rows, ""])


def info(record):
    return dict(field.partition("=")[::2] for field in record[7].split(";"))


def text(path):
    return gzip.decompress(path.read_bytes()).decode().splitlines()


class Tiers:
    """The results of one Task."""

    def __init__(self, directory):
        self.records, self.mosaic = ([line.split("\t") for line in text(directory / name) if not line.startswith("#")]
                                     for name in ("backbone.vcf.gz", "mosaic.vcf.gz"))
        names, *rows = text(directory / "unresolved.bed.gz")
        self.unresolved = [dict(zip(names.lstrip("#").split("\t"), row.split("\t"), strict=True)) for row in rows]

    @property
    def tiers(self):
        """The ID, the tier, and the kinds of evidence of each record."""
        return [(record[2], record[6], info(record)["ERROR_MODES"]) for record in self.records]

    @property
    def genotypes(self):
        """The tier, the genotype, and the genotype that it had before, by ID."""
        return {record[2]: (record[6], record[9].split(":")[0], info(record).get("GENOTYPE_BEFORE")) for record in self.records}

    @property
    def graph(self):
        return {record[2]: info(record).get("GRAPH") for record in self.records}

    @property
    def depth(self):
        return {record[2]: info(record).get("DEPTH") for record in self.records}


@pytest.fixture
def start(run_directory, runtime_image):
    def start(merged=(), mosaic=(), cnvs=None, graph=None, replace=None):
        image = runtime_image("gwflow-ont-support-tiers")
        inputs = {"merged.vcf": vcf(*merged, header=CONSENSUS_HEADER), "mosaic.vcf": vcf(*mosaic, header=LONGCALLD_HEADER)}
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": image},
                            files=compress(image, inputs) | {"cnvs.json": cnvs or cnv_callset(), "answers.tsv": answers(graph or {})} | (replace or {}))
        run.task = "tiers__S1.A3" if graph is None else "resolved__S1.A3"
        run.run(run.task)
        return run
    return start


@pytest.fixture
def judge(start):
    def judge(merged=(), mosaic=(), cnvs=None, graph=None, **options):
        run = start(merged, mosaic, cnvs, graph, **options)
        run.wait(run.task)
        tiers = Tiers(run.results / "S1/A3" / run.task.partition("__")[0])
        # Nothing is lost, and every call that does not pass is in the list.
        assert [record[2] for record in tiers.records if not record[2].startswith("depth_")] == [
            line.split("\t")[2] for line in vcf(*merged).splitlines() if not line.startswith("#")]
        assert {record[2] for record in tiers.records if record[2].startswith("depth_")} == {call["id"] for call in (cnvs or cnv_callset())["cnvs"]}
        assert sorted(name for row in tiers.unresolved for name in row["records"].split(",")) == sorted(
            record[2] for record in tiers.records if record[6] == "check")
        return tiers
    return judge


def test_two_kinds_of_evidence_pass_and_one_does_not(judge):
    """Three callers that share one kind of evidence are one, also if one of them is confirmed by nothing else."""
    tiers = judge([
        merged_small(snv(500), BOTH, "agree"), merged_small(snv(1000), "deepvariant", "one_caller", "r2"), merged_small(snv(1500), "longcalld", "one_caller", "r3"),
        merged_sv("sv1", deletion(3000, 52), "sniffles2,cutesv,svpg", "one_callset"), merged_sv("sv2", deletion(4000, 52), "sniffles2,longcalld", "one_callset"),
        merged_sv("sv3", deletion(5000, 60), "sniffles2,deepvariant", "agree"),
    ])
    assert tiers.tiers == [
        ("v500", "PASS", "pileup,phased_consensus"), ("v1000", "check", "pileup"), ("v1500", "check", "phased_consensus"),
        ("sv1", "check", "read_signatures"), ("sv2", "PASS", "read_signatures,phased_consensus"), ("sv3", "PASS", "read_signatures,pileup")]
    assert [(row["region"], row["reason"], row["callers"]) for row in tiers.unresolved] == [
        ("r2", "one_caller", "deepvariant"), ("r3", "one_caller", "longcalld"), ("sv1", "one_error_mode", "sniffles2,cutesv,svpg")]


def test_a_region_in_conflict_never_passes(judge):
    """Not even a call in it that both callers have, or a structural variant with two kinds of evidence that DeepVariant contradicts."""
    tiers = judge([
        merged_small(snv(2000), BOTH, "conflict"), merged_small(snv(2040), "longcalld", "conflict"), merged_small(snv(2500), BOTH, "not_compared", "r2"),
        merged_sv("sv1", deletion(10000, 52), "sniffles2,longcalld", "conflict").replace(";GENOTYPES", ";OTHER=deepvariant:chr1_10001_DEL_49;GENOTYPES"),
    ])
    assert [(name, tier) for name, tier, _ in tiers.tiers] == [("v2000", "check"), ("v2040", "check"), ("v2500", "check"), ("sv1", "check")]
    # One line for each region, from its first to its last base, which counts from 0 as in every BED file
    assert [list(row.values()) for row in tiers.unresolved] == [
        ["chr1", "1999", "2040", "r1", "conflict", "v2000,v2040", BOTH, ".", ".,.", "none"],
        ["chr1", "2499", "2500", "r2", "not_compared", "v2500", BOTH, ".", ".", "none"],
        ["chr1", "9999", "10052", "sv1", "conflict", "sv1", "sniffles2,longcalld", "deepvariant:chr1_10001_DEL_49", ".", "none"]]


def test_the_read_depth_is_a_kind_of_evidence_of_its_own(judge):
    """The first deletion has a copy-number variant with half of its bases or more, and the reverse. The second has a longer one, and the third another type."""
    tiers = judge(
        [merged_sv("sv1", deletion(1000, 4000), "sniffles2,cutesv,svpg"), merged_sv("sv2", deletion(8000, 2000), "sniffles2"),
         merged_sv("sv3", symbolic(20000, "DUP"), "cutesv", kind="DUP", length=3000)],
        cnvs=cnv_callset(cnv(2000, 6000), cnv(7000, 12000), cnv(20000, 23000)))
    assert tiers.tiers == [
        ("sv1", "PASS", "read_signatures,read_depth"), ("depth_DEL_chr1_2000_6000", "PASS", "read_depth,read_signatures"),
        ("depth_DEL_chr1_7000_12000", "check", "read_depth"), ("sv2", "check", "read_signatures"),
        ("sv3", "check", "read_signatures"), ("depth_DEL_chr1_20000_23000", "check", "read_depth")]
    # The depth does change where the other two are, so it does not speak against them.
    assert tiers.depth["sv1"] == "changed" and tiers.depth["sv2"] == tiers.depth["sv3"] == "other_change"
    variant = tiers.records[1]
    assert variant[:7] == ["chr1", "2000", "depth_DEL_chr1_2000_6000", "N", "<DEL>", ".", "PASS"] and variant[8:] == ["GT", "./."]
    assert {key: info(variant)[key] for key in ("SVTYPE", "END", "SVLEN", "CALLERS", "MERGE", "SAME_EVENT", "COPIES")} == {
        "SVTYPE": "DEL", "END": "6000", "SVLEN": "-4000", "CALLERS": "qdnaseq", "MERGE": "bypassed", "SAME_EVENT": "sv1", "COPIES": "qdnaseq:1.04"}


def test_the_read_depth_supports_an_insertion_that_is_a_second_copy(judge):
    """It is inserted at the end of the 3000 bases that are there twice. The other one has the same place and length, and new bases."""
    copy, new = insertion(4000, "ACGTA" * 600), insertion(14_000, "ACGTA" * 600)
    tiers = judge([merged_sv("sv1", copy, "sniffles2", duplicated="1001,4000"), merged_sv("sv2", new, "sniffles2")], cnvs=cnv_callset(cnv(1000, 4000, "DUP"), cnv(11_000, 14_000, "DUP")))
    assert {name: (tier, modes) for name, tier, modes in tiers.tiers} == {
        "sv1": ("PASS", "read_signatures,read_depth"), "depth_DUP_chr1_1000_4000": ("PASS", "read_depth,read_signatures"),
        "sv2": ("check", "read_signatures"), "depth_DUP_chr1_11000_14000": ("check", "read_depth")}
    assert tiers.depth["sv1"] == "changed" and tiers.depth["sv2"] is None


def test_a_long_deletion_in_two_pieces(judge):
    """Each copy-number variant alone has less than half of the deletion. Both are inside it."""
    tiers = judge([merged_sv("sv1", deletion(1000, 9000), "sniffles2")], cnvs=cnv_callset(cnv(1000, 5000), cnv(6000, 10000)))
    assert [tier for _, tier, _ in tiers.tiers] == ["PASS"] * 3


def test_what_the_depth_cannot_say_is_no_evidence(judge):
    """The depth was not judged on chr2 and on a part of chr1, and it does not show a short deletion or an inversion."""
    tiers = judge(
        [merged_sv("sv1", deletion(1000, 900), "sniffles2"), merged_sv("sv2", deletion(8000, 4000), "sniffles2"),
         merged_sv("inside", deletion(12500, 2000), "sniffles2"), merged_sv("sv3", deletion(16000, 2000), "sniffles2"),
         merged_sv("sv4", symbolic(25000, "INV"), "cutesv", kind="INV", length=2000), merged_sv("sv5", deletion(500, 2000, "chr2"), "sniffles2")],
        cnvs=cnv_callset(regions=(("chr1", 0, 10000, None), ("chr1", 10000, 15000, NEVER_LOOKED), ("chr1", 15000, 32000, None))))
    assert tiers.depth == {"sv1": "too_short", "sv2": "not_judged", "inside": "not_judged", "sv3": "no_change", "sv4": None, "sv5": "not_judged"}
    assert {tier for _, tier, _ in tiers.tiers} == {"check"}


def test_mosaic_calls_keep_their_filter(judge):
    record = with_fields(small("longcalld", snv(4000), "0|1", "MOSAIC"), callers="longcalld", merge="mosaic").replace("4000\t.", "4000\tm1")
    tiers = judge(mosaic=[record])
    (found,) = tiers.mosaic
    assert found[6] == "MOSAIC;check" and info(found)["ERROR_MODES"] == "phased_consensus" and found[8:] == record.split("\t")[8:]
    assert tiers.records == [] and tiers.unresolved == []


def test_callers_that_make_the_same_mistakes_never_pass(start):
    """If the benchmark shows that DeepVariant and longcallD fail together, one value of the profile takes the tier from all that only they have."""
    profile = (EXAMPLE / "profile.toml").read_text().replace('"pileup"', '"phased_consensus"')
    run = start([merged_small(snv(500), BOTH, "agree")], replace={"profile.toml": profile})
    run.wait(run.task)
    assert Tiers(run.results / "S1/A3/tiers").tiers == [("v500", "check", "phased_consensus")]


def called(name, genotype, says, merge="one_caller", region=None, contig="chr1"):
    """A small variant with what each caller says itself. A caller with a filter does not call it."""
    position = int(name.strip("vx"))
    callers = ",".join(statement.split(":")[0] for statement in says.split(",") if statement.count(":") == 1)
    record = small("deepvariant", snv(position, contig), genotype, status=".").split("\t")
    record[2], record[7] = name, f"CALLERS={callers};MERGE={merge};REGION={region or name};STRATUM=elsewhere;GENOTYPES={says}"
    return "\t".join(record)


def test_the_graph_is_a_kind_of_evidence_of_its_own(judge):
    """It counts if the reads have the call on as many copies as its caller says. If no caller states a number, any number will do."""
    unknown = merged_sv("sv2", deletion(6000, 60), "cutesv", "one_callset").replace("kanpig:0/1", "kanpig:./.").replace("0/1:40", "./.:40")
    tiers = judge(
        [called("v500", "0/1", "deepvariant:0/1,longcalld:0|1", "agree"), called("v1000", "0/1", "deepvariant:0/1"), called("v1100", "0/1", "deepvariant:0/1"),
         called("v1200", "0/1", "longcalld:0|1,deepvariant:0/0:RefCall"), called("v1300", "1/1", "longcalld:1|1"), called("v1400", "0/1", "deepvariant:0/1"),
         merged_sv("sv1", deletion(3000, 52), "sniffles2,cutesv", "one_callset"), unknown, called("v2500x", "1", "longcalld:0|1", contig="chrX")],
        cnvs=cnv_callset(cnv(20000, 23000)),
        graph={"v1000": 1, "v1100": 2, "v1200": 0, "v1300": 2, "v1400": "not_in_graph", "sv1": 1, "sv2": 2, "v2500x": 1, "depth_DEL_chr1_20000_23000": "no_sequence"})
    assert tiers.tiers == [
        ("v500", "PASS", "pileup,phased_consensus"), ("v1000", "PASS", "pileup,graph_genotyping"), ("v1100", "check", "pileup"), ("v1200", "check", "phased_consensus"),
        ("v1300", "PASS", "phased_consensus,graph_genotyping"), ("v1400", "check", "pileup"), ("sv1", "PASS", "read_signatures,graph_genotyping"),
        ("sv2", "PASS", "read_signatures,graph_genotyping"), ("depth_DEL_chr1_20000_23000", "check", "read_depth"),
        ("v2500x", "PASS", "phased_consensus,graph_genotyping")]
    assert tiers.graph == {
        "v500": None, "v1000": "supports", "v1100": "other_copies", "v1200": "other_allele", "v1300": "supports", "v1400": "not_in_graph", "sv1": "supports",
        "sv2": "supports", "depth_DEL_chr1_20000_23000": "no_sequence", "v2500x": "supports"}
    # A genotype is only added where nobody could give one. The quality and the phase set of the old one go with it.
    assert {name: genotype for name, (_, genotype, before) in tiers.genotypes.items() if before} == {"sv2": "1/1"}
    assert tiers.genotypes["sv2"][2] == "./." and tiers.records[7][9] == "1/1:.:50:.:20:9,11"
    assert [(row["records"], row["graph"], row["local_assembly"]) for row in tiers.unresolved] == [
        ("v1100", "other_copies", "none"), ("v1200", "other_allele", "none"), ("v1400", "not_in_graph", "none"), ("depth_DEL_chr1_20000_23000", "no_sequence", "none")]


# Two callers with two variants near each other. DeepVariant has the first on one copy, and longcallD on both. The third variant has only longcallD.
DEEPVARIANT, LONGCALLD, NOBODY = {"v2000": "PASS", "v2040": "PASS", "v2080": "check"}, dict.fromkeys(("v2000", "v2040", "v2080"), "PASS"), dict.fromkeys(("v2000", "v2040", "v2080"), "check")


@pytest.mark.parametrize("graph, tiers, first", [
    ((1, 1, 0), DEEPVARIANT, ("0/1", None)),
    ((2, 1, 1), LONGCALLD, ("1/1", "0/1")),
    # Each side is right about one variant, or one variant of the other side is there too.
    ((2, 1, 0), NOBODY, ("0/1", None)), ((1, 1, 1), NOBODY, ("0/1", None)),
    ((1, 0, 0), NOBODY, ("0/1", None)), ((1, 1, "unclear"), NOBODY, ("0/1", None)), (("above_cap",) * 3, NOBODY, ("0/1", None)),
], ids=["DeepVariant", "longcallD", "half of each", "one more", "one less", "unclear", "above the cap"])
def test_a_conflict_passes_only_if_the_graph_supports_one_side_and_nothing_of_the_other(judge, graph, tiers, first):
    """The calls of the other side stay, and a person looks at them."""
    region = {"merge": "conflict", "region": "r1"}
    result = judge(
        [called("v2000", "0/1", "deepvariant:0/1,longcalld:1|1", **region), called("v2040", "0/1", "deepvariant:0/1,longcalld:0|1", **region),
         called("v2080", "0/1", "longcalld:0|1", **region)],
        graph=dict(zip(("v2000", "v2040", "v2080"), graph)))
    assert {name: tier for name, tier, _ in result.tiers} == tiers
    assert result.genotypes["v2000"][1:] == first and result.genotypes["v2040"][1:] == ("0/1", None)


@pytest.mark.parametrize("merge, tier", [("conflict", "check"), ("not_compared", "PASS")])
def test_the_graph_cannot_choose_between_callers_with_the_same_numbers(judge, merge, tier):
    """They can still disagree about which variants are on one copy. If they were only never compared, nothing says that they do."""
    result = judge([called(name, "0/1", "deepvariant:0/1,longcalld:0|1", merge, "r1") for name in ("v2000", "v2040")], graph={"v2000": 1, "v2040": 1})
    assert [found for _, found, _ in result.tiers] == [tier] * 2


def test_a_structural_variant_whose_copies_are_in_conflict(judge):
    """kanpig counts one copy, and DeepVariant two. Its evidence is also that of the copy-number variant that is the same event."""
    record = merged_sv("sv1", deletion(1000, 4000), "sniffles2,deepvariant", "conflict") + ""
    record = record.replace("GENOTYPES=kanpig:0/1", "GENOTYPES=kanpig:0/1,deepvariant:1/1")
    tiers = judge([record], cnvs=cnv_callset(cnv(1000, 5000)), graph={"sv1": 2, "depth_DEL_chr1_1000_5000": "no_sequence"})
    modes = {"read_signatures", "pileup", "read_depth", "graph_genotyping"}
    assert {(name, tier) for name, tier, _ in tiers.tiers} == {("sv1", "PASS"), ("depth_DEL_chr1_1000_5000", "PASS")}
    assert all(set(found.split(",")) == modes for _, _, found in tiers.tiers)
    assert tiers.genotypes["sv1"] == ("PASS", "1/1", "0/1")


def test_one_value_takes_the_evidence_of_the_graph_back(judge):
    """What it says stays in the record, but neither a tier nor a genotype depends on it."""
    profile = (EXAMPLE / "profile.toml").read_text().replace('graph_error_mode = "graph_genotyping"', 'graph_error_mode = "none"')
    assert '"none"' in profile
    region = {"merge": "conflict", "region": "r1"}
    tiers = judge([called("v1000", "0/1", "deepvariant:0/1"), called("v2000", "0/1", "deepvariant:0/1,longcalld:1|1", **region)],
                  graph={"v1000": 1, "v2000": 2}, replace={"profile.toml": profile})
    assert tiers.tiers == [("v1000", "check", "pileup"), ("v2000", "check", "pileup,phased_consensus")]
    assert tiers.graph == {"v1000": "supports", "v2000": "supports"} and tiers.genotypes["v2000"] == ("check", "0/1", None)


@pytest.mark.parametrize("graph", [{"v1000": 1}, {"v1000": 1, "v1100": 1, "v500": 1}, {"v1000": 1, "v1100": 1, "v9": 1}], ids=["one less", "a call that passes", "unknown"])
def test_answers_about_other_calls_are_refused(start, graph):
    run = start([called("v500", "0/1", "deepvariant:0/1,longcalld:0|1", "agree"), called("v1000", "0/1", "deepvariant:0/1"), called("v1100", "0/1", "deepvariant:0/1")], graph=graph)
    with pytest.raises(AssertionError):
        run.wait(run.task)
    assert "The answers of the graph are not about the calls that do not pass" in run.failure_logs()


@pytest.mark.parametrize(("replace", "reason"), [
    ({"cnvs.json": cnv_callset(cnv(10, 5000, chromosome="chr9"))}, "The copy-number callset has a contig that the merged callset does not have"),
    ({"cnvs.json": cnv_callset() | {"schema_version": 2}}, "The copy-number callset has a schema version that this Task does not know"),
    ("merged.vcf.gz", "The callset merged is incomplete: it has no end marker"),
    ("mosaic.vcf.gz", "The callset mosaic is incomplete: it has no end marker"),
])
def test_unfit_input_is_refused(start, runtime_image, replace, reason):
    if isinstance(replace, str):
        replace = {replace: compress(runtime_image("gwflow-ont-support-tiers"), {replace.removesuffix(".gz"): vcf()})[replace][:-28]}
    run = start([merged_small(snv(500), BOTH, "agree")], replace=replace)
    with pytest.raises(AssertionError):
        run.wait(run.task)
    log = run.failure_logs().replace("tiers__S1.A3", "")  # gwflow names the Task.
    assert reason in log and not any(word in log for word in ("S1", "chr", "0/1"))
