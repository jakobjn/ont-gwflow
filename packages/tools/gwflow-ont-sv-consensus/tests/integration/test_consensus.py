"""What is one event and what is not, who supports it, and what kanpig adds."""

import gzip
import json
from pathlib import Path

import pytest
import synthetic_svs as synthetic
from sv_callsets import breakend, call, deletion, insertion, symbolic, vcf

CALLERS = "sniffles2", "cutesv", "svpg", "longcalld"
EXAMPLE = Path(__file__).resolve().parents[2] / "example"
INSERTED = synthetic.INSERTED["chr1"]
KARYOTYPE = json.loads((EXAMPLE / "karyotype.json").read_text())


def info(record):
    return dict(field.partition("=")[::2] for field in record[7].split(";"))


def supporters(record):
    """The calls that support a consensus record, by the name of their caller."""
    fields = info(record)
    return {caller: fields[caller.upper()].split(",") for caller in CALLERS if caller.upper() in fields}


def retained(results):
    """The records of the consensus, and the rows of the table with every raw call."""
    lines = gzip.decompress((results / "consensus.vcf.gz").read_bytes()).decode().splitlines()
    header, = (line for line in lines if line.startswith("#CHROM"))
    assert header.split("\t")[8:] == ["FORMAT", "S1"], header
    names, *rows = ((results / "raw_calls.tsv").read_text().splitlines())
    return [line.split("\t") for line in lines if not line.startswith("#")], [dict(zip(names.split("\t"), row.split("\t"))) for row in rows]


def check_that_no_call_is_lost(callsets, records, rows):
    """Every allele of every callset has one row, and the table and the consensus say the same."""
    alleles = [(caller, fields[0], fields[1]) for caller in CALLERS for line in gzip.decompress(callsets[caller]).decode().splitlines()
               if not line.startswith("#") for fields in [line.split("\t")] for _ in fields[4].split(",")]
    assert sorted((row["caller"], row["contig"], row["position"]) for row in rows) == sorted(alleles)
    assert len({(row["caller"], row["id"]) for row in rows}) == len(rows)
    by_consensus = {record[2]: {(caller, name) for caller, names in supporters(record).items() for name in names} for record in records}
    in_table = {name: set() for name in by_consensus}
    for row in rows:
        if row["status"] == "supports":
            in_table[row["consensus"]].add((row["caller"], row["id"]))
        else:
            assert row["status"] in ("rejected_by_caller", "too_short")
    assert in_table == by_consensus and all(by_consensus.values())


@pytest.fixture
def start(run_directory, runtime_image):
    """Run the example with other callsets, which are empty if the test does not name them."""
    def start(files=None, **calls):
        callsets = {caller: vcf(*calls.get(caller, ())) for caller in CALLERS}
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-sv-consensus")},
                            files={f"{caller}.vcf.gz": content for caller, content in callsets.items()} | (files or {}))
        run.callsets = callsets
        run.run()
        return run
    return start


@pytest.fixture
def combine(start):
    def combine(files=None, **calls):
        run = start(files, **calls)
        run.wait()
        records, rows = retained(run.results / "S1/A3/sv-consensus")
        check_that_no_call_is_lost(run.callsets, records, rows)
        return records, rows
    return combine


def test_the_same_event_of_four_callers_is_one_call(combine):
    """Positions and lengths differ a little, a sequence can be in lower case or missing, and longcallD gives no ID."""
    records, _ = combine(
        sniffles2=[deletion("chr1", 4000, 300, "s1"), symbolic("chr1", 7500, "INS", 401, "s2")],
        cutesv=[deletion("chr1", 4003, 299, "c1"), insertion("chr1", 7502, INSERTED, "c2")],
        svpg=[deletion("chr1", 3998, 301, "p1"), insertion("chr1", 7500, INSERTED.lower(), "p2")],
        longcalld=[deletion("chr1", 4000, 300, "."), insertion("chr1", 7500, INSERTED, ".")],
    )
    assert [(record[1], info(record)["SVTYPE"], info(record)["SVLEN"]) for record in records] == [("4000", "DEL", "-300"), ("7500", "INS", "400")]
    assert [supporters(record) for record in records] == [
        {"sniffles2": ["s1"], "cutesv": ["c1"], "svpg": ["p1"], "longcalld": ["chr1_4000_DEL_300"]},
        {"sniffles2": ["s2"], "cutesv": ["c2"], "svpg": ["p2"], "longcalld": ["chr1_7500_INS_400"]}]
    assert {info(record)["ERROR_MODES"] for record in records} == {"read_signatures,phased_consensus"}
    assert not any("CANNOT_CALL" in info(record) or "REJECTED" in info(record) for record in records)


def test_three_callers_with_the_same_evidence_are_one_error_mode(combine):
    (record,), _ = combine(**{caller: [deletion("chr1", 4000, 300, caller)] for caller in ("sniffles2", "cutesv", "svpg")})
    assert supporters(record).keys() == {"sniffles2", "cutesv", "svpg"} and info(record)["ERROR_MODES"] == "read_signatures"
    # Nothing in the record counts the callers.
    assert not {"3", "1"} & set(info(record).values())


def test_different_events_stay_apart(combine):
    other = synthetic.GENOME["chr2"][10000:10400]
    records, _ = combine(
        # Of these two on the two copies of a chromosome, the second is the call of cuteSV too.
        sniffles2=[insertion("chr1", 7500, INSERTED, "s1"), insertion("chr1", 7500, INSERTED[:300], "s2"), deletion("chr1", 21000, 100, "s3")],
        # Another sequence of the same length, and a deletion that is a tenth shorter
        cutesv=[insertion("chr1", 7500, INSERTED[:300], "c1"), insertion("chr1", 7501, other, "c2"), deletion("chr1", 21000, 90, "c3")],
        # The same insertion 501 bases away, and two similar calls of one caller
        svpg=[insertion("chr1", 8002, INSERTED, "p1"), deletion("chr2", 3000, 120, "p2"), deletion("chr2", 3003, 119, "p3")],
    )
    assert sorted(sorted(sum(supporters(record).values(), [])) for record in records) == [
        ["c1", "s2"], ["c2"], ["c3"], ["p1"], ["p2"], ["p3"], ["s1"], ["s3"]]


def test_a_duplication_is_the_same_event_as_an_insertion_of_its_bases(combine):
    """SVPG and longcallD can only call it as an insertion. The one of the other place, as in SVPG's own calls, stays apart."""
    copied = synthetic.GENOME["chr1"][11000:11400]
    records, rows = combine(
        sniffles2=[symbolic("chr1", 11000, "DUP", 400, "s1"), symbolic("chr1", 14000, "DUP", 1500, "s2")],
        cutesv=[symbolic("chr1", 11001, "DUP", 401, "c1")],
        svpg=[insertion("chr1", 11000, copied, "p1"), insertion("chr1", 14610, synthetic.GENOME["chr1"][14610:15500] + synthetic.GENOME["chr1"][14000:14610], "p2")],
    )
    merged, duplicated, inserted = records
    assert supporters(merged) == {"sniffles2": ["s1"], "cutesv": ["c1"], "svpg": ["p1"]}
    assert info(merged)["SVTYPE"] == "INS" and info(merged)["CALLED_AS"] == "DUP,INS"
    assert merged[4] == merged[3] + copied
    assert supporters(duplicated) == {"sniffles2": ["s2"]} and supporters(inserted) == {"svpg": ["p2"]}
    assert info(duplicated)["CANNOT_CALL"] == "svpg,longcalld" and "CANNOT_CALL" not in info(inserted)
    assert {row["type"] for row in rows} == {"DUP", "INS"}
    # The record of an insertion says which bases are there twice, and one of a duplication says it by its ends.
    assert [info(record).get("DUPLICATED") for record in records] == ["11001,11400", None, "14001,15500"]


def with_errors(bases):
    """The bases as a read has them: one error in 50, which changes, leaves out, or adds a base."""
    errors = {25: lambda base: "ACGT"["CGTA".index(base)], 75: lambda base: "", 125: lambda base: base + base}
    return "".join(errors.get(place % 150, str)(base) for place, base in enumerate(bases))


def test_an_insertion_that_copies_the_bases_beside_it_is_a_duplication(combine):
    """Most callers write a short duplication so, and place the copy before, behind, or inside of the original."""
    one, two = (synthetic.GENOME[name] for name in ("chr1", "chr2"))
    records, _ = combine(
        sniffles2=[insertion("chr1", 11000, one[11000:11400], "before"), insertion("chr1", 14900, one[14000:14900].lower(), "behind"),
                   insertion("chr1", 18200, with_errors(one[18200:18900] + one[18000:18200]), "inside")],
        longcalld=[insertion("chr1", 23000, one[8000:8400], "."), insertion("chr1", 26000, one[26000:26200] + two[9000:9200], ".")],
        cutesv=[symbolic("chr1", 28000, "INS", 400, "no_sequence"), insertion("chr2", 3000, INSERTED, "new")],
    )
    found = {next(iter(supporters(record).values()))[0]: info(record).get("DUPLICATED") for record in records}
    first, last = map(int, found.pop("inside").split(","))
    # The errors hide a few bases of the ends.
    assert abs(first - 18001) <= 5 and abs(last - 18900) <= 5
    # Neither a copy of another place, nor one of which only a half is from here, nor new bases
    assert found == {"before": "11001,11400", "behind": "14001,14900", "chr1_23000_INS_400": None, "chr1_26000_INS_400": None, "no_sequence": None, "new": None}


def test_a_letter_that_vcf_does_not_allow_becomes_an_n(combine):
    """GRCh38 has a few letters such as M and R, and a caller copies them from the reference."""
    sequence = bytearray(synthetic.GENOME["chr1"].encode())
    for position, letter in ((4100, "M"), (14000, "R"), (26000, "Y"), (28000, "k")):
        sequence[position - 1] = ord(letter)
    letters = sequence.decode()
    records, _ = combine(
        files={"genome.fa": (EXAMPLE / "genome.fa").read_text().replace(synthetic.GENOME["chr1"], letters)},
        sniffles2=[call("chr1", 4000, "s1", ref=letters[3999:4300], alt=letters[3999], SVTYPE="DEL", SVLEN=-300, END=4300),
                   call("chr1", 14000, "s2", ref="R", alt="<DUP>", SVTYPE="DUP", SVLEN=1500, END=15500), call("chr1", 28000, "s3", ref="k", alt="k" + INSERTED, SVTYPE="INS", SVLEN=400, END=28000)],
        cutesv=[call("chr1", 26000, "c1", ref="Y", alt="Y[chr2:7001[", SVTYPE="BND")],
    )
    assert [(record[1], record[3], record[4]) for record in records] == [
        ("4000", letters[3999:4300].replace("M", "N"), letters[3999]), ("14000", "N", "<DUP>"), ("26000", "N", "N[chr2:7001["), ("28000", "N", "N" + INSERTED)]


def test_an_inversion_is_one_event_with_its_breakends(combine):
    (record,), _ = combine(
        sniffles2=[symbolic("chr1", 16006, "INV", 1986, "s1"), breakend("chr1", 16006, "t]chr1:18000]", "s2"), breakend("chr1", 16007, "[chr1:17994[t", "s3"),
                   breakend("chr1", 17993, "[chr1:16008[t", "s4"), breakend("chr1", 18000, "t]chr1:16006]", "s5")],
        cutesv=[symbolic("chr1", 16005, "INV", 1988, "c1"), symbolic("chr1", 16006, "INV", 1989, "c2")],
    )
    assert supporters(record) == {"sniffles2": ["s1", "s2", "s3", "s4", "s5"], "cutesv": ["c1", "c2"]}
    assert record[1] == "16006" and record[4] == "<INV>" and info(record)["SVLEN"] == "1986" and info(record)["END"] == "17992"
    assert info(record)["CALLED_AS"] == "INV,BND" and info(record)["CANNOT_CALL"] == "svpg,longcalld"


def test_breakends_are_compared_whichever_side_they_are_described_from(combine):
    """A balanced translocation has two junctions, and each of them can be described from both chromosomes."""
    records, _ = combine(
        cutesv=[breakend("chr1", 26000, "t[chr2:7001[", "c1"), breakend("chr1", 26001, "]chr2:7000]t", "c2"), breakend("chr1", 30000, "t]chr2:9000]", "c3")],
        svpg=[breakend("chr2", 7003, "]chr1:26002]t", "p1"), breakend("chr2", 7000, "t[chr1:26001[", "p2"), breakend("chr2", 9000, "t]chr1:30000]", "p3"),
              breakend("chr2", 9000, "[chr1:30000[t", "p4")],
    )
    letters = {position: synthetic.GENOME["chr1"][position - 1] for position in (26000, 26001, 30000)}
    assert {(record[0], record[1], record[4]): supporters(record) for record in records} == {
        ("chr1", "26000", f"{letters[26000]}[chr2:7001["): {"cutesv": ["c1"], "svpg": ["p1"]},
        ("chr1", "26001", f"]chr2:7000]{letters[26001]}"): {"cutesv": ["c2"], "svpg": ["p2"]},
        ("chr1", "30000", f"{letters[30000]}]chr2:9000]"): {"cutesv": ["c3"], "svpg": ["p3"]},
        ("chr1", "30000", f"[chr2:9000[{letters[30000]}"): {"svpg": ["p4"]}}
    # Sniffles2 2.8.1 reports only the breakends that turn a piece around.
    assert [info(record)["CANNOT_CALL"] for record in records] == ["sniffles2,longcalld", "sniffles2,longcalld", "longcalld", "longcalld"]


def test_a_call_that_its_own_caller_rejects_is_no_support(combine):
    (record,), rows = combine(
        sniffles2=[symbolic("chr1", 11000, "DUP", 1500, "s1")],
        cutesv=[symbolic("chr1", 11001, "DUP", 1501, "c1", status="q5", genotype="0/0"), deletion("chr1", 21000, 90, "c2", genotype="0/0")],
        svpg=[deletion("chr2", 3000, 120, "p1", status="hom_ref")],
    )
    assert supporters(record) == {"sniffles2": ["s1"]} and info(record)["REJECTED"] == "cutesv:c1"
    assert {row["id"]: (row["status"], row["consensus"], row["filter"], row["genotype"]) for row in rows} == {
        "s1": ("supports", record[2], "PASS", "0/1"), "c1": ("rejected_by_caller", record[2], "q5", "0/0"),
        "c2": ("rejected_by_caller", ".", "PASS", "0/0"), "p1": ("rejected_by_caller", ".", "hom_ref", "0/1")}


def test_a_short_allele_counts_only_with_a_long_one(combine):
    """longcallD can have two alleles in one record, and one of them can be a small variant."""
    bases = synthetic.GENOME["chr1"]
    two = call("chr1", 21000, ".", ref=bases[20999:21060], alt=f"{bases[20999]},{bases[20999:21030]}", genotype="1|2", SVTYPE="DEL", SVLEN="-60,-30", END=21060)
    (first, second), rows = combine(
        longcalld=[two, deletion("chr2", 3000, 49, ".")], sniffles2=[deletion("chr2", 3000, 50, "s1")])
    assert supporters(first) == {"longcalld": ["chr1_21000_DEL_60"]}
    assert supporters(second) == {"longcalld": ["chr2_3000_DEL_49"], "sniffles2": ["s1"]} and info(second)["SVLEN"] == "-50"
    assert [(row["id"], row["status"]) for row in rows if row["consensus"] == "."] == [("chr1_21000_DEL_30", "too_short")]


def test_kanpig_genotypes_and_does_not_decide(combine, runtime_image, tmp_path):
    person = [[("chr1", 0, 4000), ("chr1", 4300, 32000)], [("chr1", 0, 32000)], [("chr2", 0, 12000)], [("chr2", 0, 12000)]]
    files = synthetic.align(runtime_image("gwflow-ont-minimap2"), tmp_path, synthetic.reads(person=person))
    long = (synthetic.GENOME["chr2"][:9000] + synthetic.GENOME["chrX"])[:10001]
    records, _ = combine(
        sniffles2=[deletion("chr1", 4000, 300, "present"), deletion("chr1", 21500, 200, "absent"), symbolic("chr1", 11000, "DUP", 1500, "duplicated"),
                   insertion("chr2", 9000, long, "too_long"), deletion("chr2", 13000, 400, "without_reads")],
        files=files,
    )
    found = {supporters(record)["sniffles2"][0]: (info(record)["KANPIG"], record[9].split(":")[0]) for record in records}
    assert found == {"present": ("alternate", "0|1"), "absent": ("reference", "0|0"), "duplicated": ("not_tried", "./."),
                     "too_long": ("not_tried", "./."), "without_reads": ("no_answer", "./.")}
    assert {record[8] for record in records} == {"GT:GQ:SQ:PS:DP:AD"} and {record[6] for record in records} == {"."}


@pytest.mark.parametrize("empty", [*CALLERS, "all"])
def test_a_callset_can_be_empty(combine, empty):
    calls = {caller: [deletion("chr1", 4000, 300, "." if caller == "longcalld" else caller)] for caller in CALLERS if empty not in (caller, "all")}
    records, _ = combine(**calls)
    assert [set(supporters(record)) for record in records] == ([] if empty == "all" else [set(CALLERS) - {empty}])


def test_calls_that_kanpig_cannot_genotype_are_enough(combine):
    """kanpig fails if it gets nothing that it can genotype."""
    (record,), _ = combine(cutesv=[symbolic("chr1", 16005, "INV", 1988, "c1")])
    assert info(record)["KANPIG"] == "not_tried"


@pytest.mark.parametrize("sexes, haploid", [("XY", True), ("XX", False), ("XXY", False), ("not_confident", False)])
def test_kanpig_expects_one_copy_of_chrx_and_chry_of_a_sample_with_one_of_each(combine, sexes, haploid):
    """The person has one copy of each. So the same reads show what kanpig was told."""
    calls = [deletion("chrX", 5000, 150, "x"), deletion("chrX", 9500, 100, "pseudoautosomal"), insertion("chrY", 4000, synthetic.INSERTED["chrY"], "y")]
    records, _ = combine({"karyotype.json": KARYOTYPE | {"sex_chromosomes": sexes}}, sniffles2=calls)
    alternate = "1" if haploid else "1|1"
    assert [record[9].split(":")[0] for record in records] == [alternate, "0|0", alternate]


def test_the_consensus_is_the_same_in_every_run(start):
    names = {caller: EXAMPLE / f"{caller}.vcf.gz" for caller in CALLERS}
    runs = [start({f"{caller}.vcf.gz": path for caller, path in names.items()}) for _ in range(2)]
    contents = []
    for run in runs:
        run.wait()
        results = run.results / "S1/A3/sv-consensus"
        contents.append([retained(results), *((results / name).read_bytes() for name in ("consensus.vcf.gz", "raw_calls.tsv"))])
    assert contents[0] == contents[1] and len(contents[0][0][0]) > 8


def refused(run):
    with pytest.raises(AssertionError) as failure:
        run.wait()
    assert not (run.results / "S1/A3/sv-consensus").exists()
    assert "Traceback" not in str(failure.value)
    return str(failure.value)


@pytest.mark.parametrize("name", CALLERS)
def test_a_callset_of_another_sample_is_refused(start, name):
    assert f"The callset of {name} is not of this sample alone" in refused(start({f"{name}.vcf.gz": vcf(sample="S2")}))


BAM = EXAMPLE / "alignment.bam"


@pytest.mark.parametrize("content, reason", [(BAM.read_bytes()[:-28], "The alignment is incomplete"), (synthetic.damaged(BAM), "Truvari or kanpig failed")],
                         ids=["without its end", "with a damaged block"])
def test_a_damaged_alignment_fails_the_job(start, content, reason):
    """kanpig itself accepts one that stops too early."""
    assert reason in refused(start({"alignment.bam": content}, sniffles2=[deletion("chrX", 5000, 150, "x"), deletion("chr2", 3000, 120, "s1")]))


def test_the_pseudoautosomal_regions_are_needed_for_every_karyotype(start):
    for sexes in ("XX", "XY"):
        run = start({"karyotype.json": KARYOTYPE | {"sex_chromosomes": sexes}, "par.bed": "chrX\t0\t1000\n"})
        assert "par.bed has no region on chrY" in refused(run)


def test_the_messages_go_to_a_closed_file(start):
    run = start(sniffles2=[deletion("chr1", 4000, 300, "s1")])
    run.wait()
    log, = run.path.glob("work/**/consensus.log")
    assert "Finished collapse" in log.read_text() and "kanpig" in log.read_text() and not log.stat().st_mode & 0o007
    assert not any(b"kanpig" in path.read_bytes() or b"collapse" in path.read_bytes() for path in run.path.glob(".gwf/logs/**/*.std*"))
