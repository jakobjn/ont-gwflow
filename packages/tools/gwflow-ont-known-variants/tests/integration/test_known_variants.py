"""Invented records in the formats of the real files: CoLoRSdb 1.2.0, the 1000 Genomes samples with Oxford Nanopore reads, gnomAD 4.1 and gnomAD-SV 4.1, and ClinVar."""

import gzip
import json
from pathlib import Path

import integrated_files as files
import pytest
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_ranked_candidates import CANDIDATE_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import CONTIGS, deletion, depth_deletion, record

ENTRIES = {"$schema": CANDIDATE_SCHEMA["$schema"], "type": "object", "properties": {name: CANDIDATE_SCHEMA["properties"][name] for name in ("frequencies", "clinvar")}, "$defs": CANDIDATE_SCHEMA["$defs"]}
FIRST = "chr1", 5, "A", "T"  # Every database has some record that nobody asks for.


def colors(contig, position, ref, alt, ac, an=2854, hom=0, hemi=0, extra=""):
    info = f"{extra}AF={ac / an:.6g};AC={ac};AN={an};NS={an // 2};AC_Hom={hom};AC_Het={ac - hom - hemi};AC_Hemi={hemi};HWE=1;ExcHet=0.5;nhomalt={hom // 2 + hemi}"
    return [contig, position, ".", ref, alt, ".", ".", info]


def gnomad(contig, position, ref, alt, ac, an, nhomalt=0, tier="PASS", ac_xy=0, non_par=False):
    info = f"AC={ac};AN={an};AF={ac / an if an else 0:.6g};AC_XY={ac_xy};nhomalt={nhomalt}" + (";non_par" if non_par else "")
    return [contig, position, ".", ref, alt, ".", tier, info]


def gnomad_sv(contig, start, end, kind, ac=None, an=126_092, tier="PASS", length=None, copies=None, homalt=0, hemi=None):
    info = f"ALGORITHMS=depth;CHR2={contig};END={end};EVIDENCE=RD;SVLEN={end - start if length is None else length};SVTYPE={kind}"
    if copies:
        info += f";CN_NUMBER={sum(copies)};CN_COUNT={','.join(map(str, copies))};CN_STATUS={','.join(map(str, range(len(copies))))}"
    else:
        info += f";AN={an};AC={ac};AF={ac / an:.6g};N_HOMALT={homalt}" + (f";N_HEMIALT_XY={hemi}" if hemi is not None else "")
    return [contig, start, f"gnomAD-SV_v3_{kind}_{contig}_{start}", "N", f"<{kind}>", 999, tier, info]


def clinvar(contig, position, name, ref, alt, significance, conditions="not_provided", **more):
    info = {"ALLELEID": f"{name}1", "CLNDN": conditions, "CLNREVSTAT": "criteria_provided,_single_submitter", "CLNSIG": significance} | more
    return [contig, position, name, ref, alt, ".", ".", ";".join(f"{key}={value}" for key, value in info.items() if value)]


def database(*rows, contigs=CONTIGS, sample=""):
    lines = ["##fileformat=VCFv4.2\n", *(f"##contig=<ID={name}" + (f",length={length}" if length else "") + ">\n" for name, length in contigs.items()), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"]
    return gzip.compress("".join([*lines, *("\t".join(map(str, row)) + sample + "\n" for row in rows)]).encode())


class Result:
    def __init__(self, directory):
        self.summary = json.loads((directory / "known_variants.json").read_text())
        self.lines = {line["id"]: line for line in files.json_lines(directory / "known_variants.jsonl.gz")}
        assert schema_problems(self.summary, ANNOTATION_SCHEMA) == []
        assert [problem for line in self.lines.values() for problem in (*schema_problems(line, LINE_SCHEMA), *schema_problems({name: line[name] for name in line if name != "id"}, ENTRIES))] == []
        self.usual = {kind: {entry["database"]: entry["state"] for entry in entries} for kind, entries in self.summary["unless_stated"].items()}

    def says(self, name):
        """What each database says about a record, if it is not the usual answer."""
        return {entry["database"]: (entry["state"], entry["count"], entry["number"]) for entry in self.lines[name].get("frequencies", ())}

    def entry(self, name, database):
        entry, = (entry for entry in self.lines[name]["frequencies"] if entry["database"] == database)
        return entry


@pytest.fixture
def compare(run_directory, runtime_image):
    def compare(wait=True, **samples):
        given = {"samples.json": {sample: [*databases] for sample, (_, databases) in samples.items()}, "unused": "unused"}
        for sample, (records, databases) in samples.items():
            given |= {f"{sample}/integrated.vcf.gz": files.callset(records)} | {f"{sample}/{name}.gz": content for name, content in databases.items()}
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-known-variants")}, cores=4, memory="4g")
        run.run()
        if wait:
            run.wait()
            return run, {sample: Result(run.results / sample) for sample in samples}
        return run
    return compare


def test_a_small_variant_is_known_only_with_the_same_alleles(compare):
    mito = {"zygosity": "mitochondrial", "copies": "many", "genotype": "./."}
    records = [
        record("chr1", 1000, "A>G", name="both"), record("chr1", 2000, "A>G", name="other_allele"), record("chr1", 3000, "CA>C", name="indel"), record("chr1", 3000, "C>T", name="same_place"),
        record("chr1", 4000, "A>G", name="filtered"), record("chr1", 5000, "A>G", name="no_genotypes"), record("chr2", 1000, "A>G", name="next_contig"), record("chrX", 20_000, "A>G", name="man"),
        record("chrX", 500, "A>G", name="par"), record("chrM", 3243, "A>G", name="mito", **mito), record("chrUn_1", 10, "A>G", name="unplaced")]
    long_reads = database(
        colors(*FIRST, 2), colors("chr1", 1000, "a", "g", 30, hom=4), colors("chr1", 2000, "A", "T", 900), colors("chr1", 3000, "C", "T", 2), colors("chr1", 3000, "CA", "C", 700, hom=300),
        colors("chr1", 3001, "A", "G", 5), colors("chrX", 20_000, "A", "G", 18, an=1818, hom=4, hemi=8), colors("chrM", 3243, "A", "G", 3, an=1427, hemi=3))
    short_reads = database(
        gnomad(*FIRST, 1, 152_000), gnomad("chr1", 1000, "A", "G", 1520, 152_000, nhomalt=20), gnomad("chr1", 4000, "A", "G", 0, 90_000, tier="AC0"), gnomad("chr1", 5000, "A", "G", 0, 0, tier="AC0;AS_VQSR"),
        gnomad("chr2", 1000, "A", "G", 76, 152_000), gnomad("chrX", 500, "A", "G", 7, 152_000, ac_xy=3), gnomad("chrX", 20_000, "A", "G", 110, 110_000, nhomalt=2, ac_xy=40, non_par=True))
    known = database(
        clinvar("1", 1000, "501", "A", "G", "Pathogenic", "Retinitis_pigmentosa|not_provided"), clinvar("1", 2000, "502", "A", "T", "Pathogenic"),
        clinvar("1", 3000, "503", "CA", "C", "Conflicting_classifications_of_pathogenicity", CLNSIGCONF="Pathogenic(1)|Benign(2)"), clinvar("1", 4000, "505", "A", "G", None, CLNSIGINCL="9:Pathogenic"),
        clinvar("MT", 3243, "504", "A", "G", "Pathogenic"), clinvar("NW_009646201.1", 1000, "506", "A", "G", "Benign"), contigs={"1": None, "MT": None})
    _, found = compare(S1=(records, {"colorsdb_small_vcf": long_reads, "gnomad_small_vcf": short_reads, "clinvar_vcf": known}))
    result = found["S1"]
    assert {name: result.says(name) for name in result.lines} == {
        "both": {"colorsdb_small_vcf": ("found", 30, 2854), "gnomad_small_vcf": ("found", 1520, 152_000)}, "indel": {"colorsdb_small_vcf": ("found", 700, 2854)}, "same_place": {"colorsdb_small_vcf": ("found", 2, 2854)},
        "filtered": {"gnomad_small_vcf": ("doubtful", 0, 90_000)}, "no_genotypes": {"gnomad_small_vcf": ("not_judged", None, None)},
        "next_contig": {"colorsdb_small_vcf": ("not_judged", None, None), "gnomad_small_vcf": ("found", 76, 152_000)}, "par": {"gnomad_small_vcf": ("found", 7, 152_000)},
        "man": {"colorsdb_small_vcf": ("found", 18, 1818), "gnomad_small_vcf": ("found", 110, 110_000)}, "mito": {"colorsdb_small_vcf": ("found", 3, 1427), "gnomad_small_vcf": ("not_judged", None, None)},
        "unplaced": {"colorsdb_small_vcf": ("not_judged", None, None), "gnomad_small_vcf": ("not_judged", None, None)}}
    assert result.usual["small"] == {"colorsdb_small_vcf": "not_found", "gnomad_small_vcf": "not_found"} and "no proof that it is rare" in result.summary["unless_stated"]["small"][0]["text"]
    people = {(name, database): (result.entry(name, database)["homozygous"], result.entry(name, database)["hemizygous"], result.entry(name, database)["reads"])
              for name in ("both", "man", "par") for database in result.says(name)}
    assert people == {("both", "colorsdb_small_vcf"): (2, 0, "long"), ("both", "gnomad_small_vcf"): (20, 0, "short"), ("man", "colorsdb_small_vcf"): (2, 8, "long"),
                      ("man", "gnomad_small_vcf"): (2, 40, "short"), ("par", "gnomad_small_vcf"): (0, 0, "short")}
    assert result.entry("both", "gnomad_small_vcf")["share"] == 0.01 and "AC0" in result.entry("filtered", "gnomad_small_vcf")["text"]
    assert {name: [(entry["id"], entry["classification"], entry["conflicting"]) for entry in line["clinvar"]] for name, line in result.lines.items() if "clinvar" in line} == {
        "both": [("501", "Pathogenic", None)], "indel": [("503", "Conflicting_classifications_of_pathogenicity", "Pathogenic(1)|Benign(2)")],
        "filtered": [("505", "no_classification_for_the_single_variant", None)], "mito": [("504", "Pathogenic", None)]}
    assert result.lines["both"]["clinvar"][0]["conditions"] == ["Retinitis_pigmentosa", "not_provided"]
    summary = result.summary
    assert (summary["records"], summary["given"], summary["annotated"], summary["nothing"], summary["left_out"]) == (11, 11, 10, 1, []) and summary["databases"] == ["colorsdb_small_vcf", "gnomad_small_vcf", "clinvar_vcf"]


def test_a_structural_variant_is_known_if_a_similar_one_is(compare):
    seq = "ACGTTGCAAC" * 100
    insertion = {"SVTYPE": "INS", "SVLEN": 300}
    records = [
        deletion("chr1", 10_000, 12_000, name="del"), deletion("chr1", 20_000, 22_000, name="del_shorter"), deletion("chr1", 30_000, 30_060, name="del_small"), record("chr1", 40_000, f"A>A{seq[:300]}", name="ins", END=40_000, **insertion),
        record("chr1", 45_000, f"A>A{seq[:300]}", name="ins_longer", END=45_000, **insertion), record("chr1", 50_000, SVTYPE="DUP", END=51_000, SVLEN=1000, name="dup"), record("chr1", 60_000, SVTYPE="INV", END=61_000, SVLEN=1000, name="inv"),
        record("chr1", 65_000, "N>N[chr2:900[", SVTYPE="BND", name="bnd"), record("chr1", 66_000, "N><INS>", SVTYPE="INS", name="no_length"), deletion("chr1", 70_000, 80_000, name="many"), depth_deletion("chr1", 70_500, 80_500),
        depth_deletion("chr1", 90_000, 99_000), depth_deletion("chr1", 130_000, 139_000), record("chr1", 110_000, SVTYPE="DUP", END=120_000, SVLEN=10_000, name="more"),
        record("chrX", 20_000, SVTYPE="DUP", END=30_000, SVLEN=10_000, name="x_dup"), deletion("chrX", 35_000, 36_000, name="x_del"), deletion("chrY", 20_000, 21_000, name="y_del")]
    long_reads = database(
        # The contigs of the real file are in the order of their names.
        colors("chr1", 5, "A", "ACGT", 3, extra="SVTYPE=INS;SVLEN=3;"), colors("chr1", 9950, seq[:0] + "A" * 2051, "A", 4, extra="SVTYPE=DEL;SVLEN=-2050;"), colors("chr1", 10_010, "A" * 1991, "A", 50, hom=6, extra="SVTYPE=DEL;SVLEN=-1990;"),
        colors("chr1", 19_300, "A" * 2001, "A", 4, extra="SVTYPE=DEL;SVLEN=-2000;"), colors("chr1", 30_000, "A", "A" + seq[:60], 8, extra="SVTYPE=INS;SVLEN=60;"),
        colors("chr1", 30_090, "A" * 61, "A", 7, extra="SVTYPE=DEL;SVLEN=-60;"), colors("chr1", 40_010, "A", "A" + seq[:215], 6, extra="SVTYPE=INS;SVLEN=215;"), colors("chr1", 40_020, "A", "A" + seq[:300], 9, extra="SVTYPE=INS;SVLEN=300;"),
        colors("chr1", 45_000, "A", "A" + seq[:500], 9, extra="SVTYPE=INS;SVLEN=500;"), colors("chr1", 50_400, "A", "A" + seq[:990], 11, extra="SVTYPE=INS;SVLEN=990;"),
        colors("chr1", 60_010, "N", "<INV>", 12, extra="SVTYPE=INV;END=61010;SVLEN=1000;"), colors("chr1", 90_500, "N", "<DEL>", 13, extra="SVTYPE=DEL;END=98900;SVLEN=-8400;"), colors("chr21", 50, "A", "ACGT", 3, extra="SVTYPE=INS;SVLEN=3;"), colors("chr2", 50, "A", "ACGT", 3, extra="SVTYPE=INS;SVLEN=3;"),
        colors("chrX", 35_000, "A" * 1001, "A", 9, an=1818, hemi=9, extra="SVTYPE=DEL;SVLEN=-1000;"))
    nanopore = database(
        ["chr1", 10_000, "chr1-10000-DEL->s1>s3-2000", "a" * 2000, "a", ".", ".", "AC=31;AN=1816;AC_Het=31;AC_Hom=0;AC_Hemi=0"], ["chr1", 50_900, "chr1-50900-COMPLEX->s5<s6>s7-1050", "A" * 100, "A" + seq[:949] + seq[:150], ".", ".", "AC=2;AN=1816;AC_Hom=0;AC_Hemi=0"],
        ["chrX", 900, "chrX-900-DEL->s8>s9-60", "A" * 61, "A", ".", ".", "AC=2;AN=1400;AC_Hom=0;AC_Hemi=1"], contigs={"chr1": None, "chrX": None}, sample="\tGT" + "\t0|0" * 5)
    short_reads = database(
        gnomad_sv("chr1", 10_000, 12_000, "DEL", 500, tier="HIGH_NCR"), gnomad_sv("chr1", 10_060, 12_060, "DEL", 1261, homalt=9), gnomad_sv("chr1", 20_000, 23_000, "DEL", 5), gnomad_sv("chr1", 40_050, 40_050, "INS", 7, length=-1),
        gnomad_sv("chr1", 60_000, 61_000, "BND", 7, tier="UNRESOLVED"), gnomad_sv("chr1", 60_000, 61_000, "CPX", 7), gnomad_sv("chr1", 60_000, 61_000, "CNV", copies=[2, 98, 900]),
        gnomad_sv("chr1", 70_000, 80_100, "CNV", copies=[2, 98, 800, 100]), gnomad_sv("chr1", 110_000, 120_000, "CNV", copies=[1, 49, 800, 140, 10]),
        gnomad_sv("chrX", 20_000, 30_000, "CNV", copies=[2, 500, 400, 98]), gnomad_sv("chrX", 35_010, 36_010, "DEL", 90, an=94_000, homalt=1, hemi=30), gnomad_sv("chrY", 20_000, 21_000, "DEL", 90, an=29_000, tier="REFERENCE_ARTIFACT", hemi=90))
    _, found = compare(S1=(records, {"colorsdb_sv_vcf": long_reads, "ont1000g_sv_vcf": nanopore, "gnomad_sv_vcf": short_reads}))
    result = found["S1"]
    none, no_type = ("not_judged", None, None), {name: ("not_judged", None, None) for name in ("colorsdb_sv_vcf", "ont1000g_sv_vcf", "gnomad_sv_vcf")}
    assert {name: result.says(name) for name in result.lines} == {
        # The most similar record counts. One that gnomAD calls unreliable comes after every other one, although its ends are the same.
        "del": {"colorsdb_sv_vcf": ("found", 50, 2854), "ont1000g_sv_vcf": ("found", 31, 1816), "gnomad_sv_vcf": ("found", 1261, 126_092)},
        # 60 bases that are 90 bases away: in a repeat, each caller has its own place for the same change.
        "del_small": {"colorsdb_sv_vcf": ("found", 7, 2854)},
        # An insertion with the same length is more similar than one that is a little closer.
        "ins": {"colorsdb_sv_vcf": ("found", 9, 2854)},
        "dup": {"colorsdb_sv_vcf": ("found", 11, 2854), "ont1000g_sv_vcf": ("found", 2, 1816)}, "inv": {"colorsdb_sv_vcf": ("found", 12, 2854), "ont1000g_sv_vcf": none},
        "bnd": no_type, "no_length": no_type, "many": {"gnomad_sv_vcf": ("found", 100, 1000)}, "depth_DEL_chr1_70500_80500": {"gnomad_sv_vcf": ("found", 100, 1000)}, "more": {"gnomad_sv_vcf": ("found", 150, 1000)},
        # The ends of a variant from read depth are not exact, so only the overlap says that it is the same.
        "depth_DEL_chr1_90000_99000": {"colorsdb_sv_vcf": ("found", 13, 2854)},
        # Of a man, two copies of chrX are a duplication.
        "x_dup": {"gnomad_sv_vcf": none}, "x_del": {"colorsdb_sv_vcf": ("found", 9, 1818), "gnomad_sv_vcf": ("found", 90, 94_000)},
        "y_del": {"colorsdb_sv_vcf": none, "ont1000g_sv_vcf": none, "gnomad_sv_vcf": ("doubtful", 90, 29_000)}}
    best = result.entry("del", "colorsdb_sv_vcf")
    assert best["match"] == {"id": None, "rule": "similar", "contig": "chr1", "position": 10_010, "end": 12_000, "length": 1990, "others": 1} and (best["homozygous"], best["hemizygous"]) == (3, 0)
    assert result.entry("many", "gnomad_sv_vcf") | {"unit": "people", "homozygous": 2} == result.entry("many", "gnomad_sv_vcf") and result.entry("x_del", "gnomad_sv_vcf")["hemizygous"] == 30
    assert "men and women together" in result.entry("x_dup", "gnomad_sv_vcf")["text"] and "1,990 bases at chr1:10,010" in best["text"]
    assert result.usual["structural"] == {"colorsdb_sv_vcf": "not_found", "ont1000g_sv_vcf": "not_found", "gnomad_sv_vcf": "not_found"}
    assert result.usual["copy_number"] == {"colorsdb_sv_vcf": "not_judged", "ont1000g_sv_vcf": "not_judged", "gnomad_sv_vcf": "not_found"}
    assert (result.summary["records"], result.summary["annotated"], result.summary["nothing"]) == (17, 14, 3)


def test_a_missing_database_is_named_and_a_wrong_one_stops_the_task(compare):
    records = [record("chr1", 1000, name="secret"), deletion("chr1", 10_000, 12_000)]
    small, structural = colors("chr1", 1000, "A", "G", 30), colors("chr1", 5, "A", "ACGT", 3, extra="SVTYPE=INS;SVLEN=3;")
    _, found = compare(S1=(records, {"colorsdb_small_vcf": database(small)}), S2=([], {"colorsdb_sv_vcf": database(structural), "clinvar_vcf": database(clinvar("1", 5, "1", "A", "T", "Benign"))}))
    assert found["S1"].usual == {"small": {"colorsdb_small_vcf": "not_found", "gnomad_small_vcf": "not_used"}, "structural": dict.fromkeys(("colorsdb_sv_vcf", "ont1000g_sv_vcf", "gnomad_sv_vcf"), "not_used"),
                                 "copy_number": dict.fromkeys(("colorsdb_sv_vcf", "ont1000g_sv_vcf", "gnomad_sv_vcf"), "not_used")}
    assert (found["S2"].summary["records"], found["S2"].lines) == (0, {})
    wrong = {
        "Order": (database(colors("chr2", 5, "A", "G", 2), small), "colorsdb_small_vcf is not in the order of the genome"), "Empty": (database(), "colorsdb_small_vcf has no records for this genome"),
        "Build": (database(small, contigs={"chr1": 249_250_621}), "colorsdb_small_vcf is for another genome: chr1 has another length"), "Cut": (database(*[small] * 5000)[:-200], "colorsdb_small_vcf cannot be read to its end"),
        "Several": (database(colors("chr1", 1000, "A", "G,T", 30)), "colorsdb_small_vcf has a record with several alternative alleles")}
    run = compare(wait=False, **{name: (records, {"colorsdb_small_vcf": content}) for name, (content, _) in wrong.items()})
    for name, (_, reason) in wrong.items():
        with pytest.raises(AssertionError):
            run.wait(f"known__{name}")
    logs = run.failure_logs()
    assert [reason for _, reason in wrong.values() if reason not in logs] == [] and "secret" not in logs
    assert not [name for name in wrong if (run.results / name / "known_variants.json").exists()]


def test_other_users_cannot_read_which_variants_there_are(compare):
    run, _ = compare(S1=([record("chr1", 1000, name="secret")], {"colorsdb_small_vcf": database(colors("chr1", 1000, "A", "G", 30))}))
    assert files.open_to_others(run, "secret") == []
