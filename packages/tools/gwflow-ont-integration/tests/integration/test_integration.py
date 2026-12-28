"""What becomes of each kind of evidence in the integrated callset, and what a reader is told about places without an answer."""

import csv
import gzip
import json
import random
import re
from collections import Counter
from pathlib import Path

import evidence_files as files
import pytest
from evidence_files import NEVER, Module, cnvs, depth_record, gvcf, large, locus, mosaic, small
from gwflow_ont_integrated_callset import FINDINGS_SCHEMA, GENE_COLUMNS, INFO, REASONS, UNANSWERED_COLUMNS, WHY_CHECK, ZYGOSITIES
from gwflow_ont_module_result import ModuleResult
from gwflow_ont_samples import schema_problems
from karyotype_documents import karyotype

GENES = [("chr1", 10_000, 20_000, "GENE_A"), ("chr1", 40_000, 50_000, "GENE_B"), ("chr1", 81_000, 84_000, "GENE_C"), ("chrX", 5_000, 15_000, "GENE_P"), ("chrX", 20_000, 30_000, "GENE_X"),
         ("chrY", 20_000, 30_000, "GENE_Y"), ("chr21", 10_000, 20_000, "GENE_21"), ("chrM", 100, 1000, "MT-A")]
EXONS = {"GENE_A": [(10_000, 11_000), (10_500, 12_000), (19_000, 20_000)]}
PARAMETERS = {"min_genotype_quality": 20, "max_distance": 500, "min_calls_against": 3, "max_share_against": 0.35, "confirm": [{"name": "not_validated", "reason": "Nothing is validated yet."}]}


def never_assessed():
    return Module("never_assessed", (NEVER, "always", "Another gene is almost the same."))


class Result:
    """The retained files of one sample."""

    def __init__(self, directory):
        self.directory = directory
        self.header, self.records = [], {}
        for line in gzip.open(directory / "integrated.vcf.gz", "rt"):
            if line.startswith("#"):
                self.header.append(line)
                continue
            contig, position, name, ref, alt, _, tier, info, keys, values = line.rstrip("\n").split("\t")
            info = dict(item.partition("=")[::2] for item in info.split(";"))
            sample = dict(zip(keys.split(":"), values.split(":"), strict=True))
            assert name not in self.records
            self.records[name] = info | sample | {"place": (contig, int(position)), "tier": tier, "alleles": (ref, alt), "why": info.get("WHY_CHECK")}
        self.findings = json.loads((directory / "findings.json").read_text())
        self.metrics = json.loads((directory / "metrics.json").read_text())
        self.unanswered = [dict(zip(UNANSWERED_COLUMNS, line.split("\t"), strict=True)) for line in gzip.open(directory / "unanswered.bed.gz", "rt").read().splitlines()[1:]]
        with (directory / "genes.tsv").open(newline="") as rows:
            self.genes = {row["gene_name"]: row for row in csv.DictReader(rows, delimiter="\t")}

    def of(self, *names):
        """The fields of each record by its ID."""
        return {name: tuple(record.get(field) for field in names) for name, record in self.records.items()}

    def gaps(self, question, contig="chr1"):
        return [(int(row["start"]), int(row["end"]), row["reason"]) for row in self.unanswered if row["question"] == question and row["contig"] == contig]


def check(result):
    """What holds for every sample."""
    assert schema_problems(result.findings, FINDINGS_SCHEMA) == []
    names = [line.split("=<ID=")[1].split(",")[0] for line in result.header if line.startswith("##INFO=<ID=")]
    assert len(names) == len(set(names)) and {*INFO} <= {*names}
    order = [line.split("=<ID=")[1].split(",")[0] for line in result.header if line.startswith("##contig")]
    places = [(order.index(record["place"][0]), record["place"][1]) for record in result.records.values()]
    assert places == sorted(places)
    for name, record in result.records.items():
        used = {field for field in record if field.isupper()} - {"GT", "GQ", "PS"}
        assert used <= {*names}, name
        assert record["ZYGOSITY"] in ZYGOSITIES and {*(record["why"] or "").split(",")} - {""} <= {*WHY_CHECK}, name
        assert (record["tier"] == "PASS") == (record["why"] is None), name
    linked = {(finding["id"], record) for module in result.findings["modules"] for part in module["loci"] for finding in part["findings"] or () for record in finding["records"]}
    assert linked == {(finding, name) for name, record in result.records.items() for finding in record.get("FINDINGS", "").split(",") if finding}
    assert {row["reason"] for row in result.unanswered} <= {*REASONS}
    # The callable places are exactly the ones that have no reason against a small variant.
    lengths = {name: int(line.split("length=")[1].rstrip(">\n")) for name, line in zip(order, (line for line in result.header if line.startswith("##contig")))}
    places = [line.split("\t") for line in gzip.open(result.directory / "callable.bed.gz", "rt").read().splitlines()]
    for contig, length in lengths.items():
        bases = [0] * (length + 1)
        for start, end, _ in result.gaps("small", contig):
            bases[start:end] = [1] * (end - start)
        callable_bases = [(int(start), int(end)) for name, start, end in places if name == contig]
        assert sum(end - start for start, end in callable_bases) == bases[:length].count(0) and not any(any(bases[start:end]) for start, end in callable_bases), contig


def messages(run):
    return "\n".join(path.read_text() for name in ("cover", "integrate") for path in run.path.rglob(f"{name}.log"))


@pytest.fixture
def integrate(run_directory, runtime_image, tmp_path):
    """Integrate samples, each given by the parts that differ from an ordinary one. Return the run directory, and the result of each sample."""
    def integrate(parameters=PARAMETERS, wait=True, genes=GENES, **samples):
        given = {"genes.gff3.gz": files.annotation(genes, EXONS), "par.bed": "".join(f"{name}\t{start}\t{end}\n" for name, start, end in files.PAR)}
        request = {"parameters": parameters, "samples": {}}
        for sample, parts in samples.items():
            modules, contigs = parts.get("modules", [never_assessed()]), parts.get("contigs", files.CONTIGS)
            documents = {module.document.module: module for module in modules}
            request["samples"][sample] = [*documents]
            for module in modules:
                module.document.sample = sample
            given |= {f"{sample}/{name}": content for name, content in {
                "phased.vcf.gz": files.callset(parts.get("records", ()), sample, contigs=contigs), "mosaic.vcf.gz": files.callset(parts.get("mosaic", ()), sample, files.MOSAIC, contigs),
                "calls.g.vcf.gz": parts.get("gvcf") or gvcf(contigs=contigs), "cnvs.json": parts.get("cnvs", cnvs()), "karyotype.json": parts.get("karyotype", karyotype()),
                "blocks.bed": parts.get("blocks", files.blocks(("chr1", 0, 100_000))), "genes.tsv": files.phase_genes(genes, parts.get("states", {})),
                "phased.vcf.gz.tbi": b"unused", "mosaic.vcf.gz.tbi": b"unused",
                **{f"modules/{name}.json": module.text(tmp_path / f"{sample}_{name}.json") for name, module in documents.items()}, **parts.get("files", {})}.items()}
        given["samples.json"] = request
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-integration")}, cores=2, memory="8g")
        run.run()
        if not wait:
            return run
        try:
            run.wait()
        except AssertionError as error:  # The messages of a program are only in the work directory.
            raise AssertionError(f"{error}\n{messages(run)}") from None
        found = {sample: Result(run.results / sample) for sample in samples}
        for result in found.values():
            check(result)
        return run, found
    return integrate


def test_every_record_stays_and_what_only_a_module_has_is_added(integrate):
    records = [small("chr1", 1000), small("chr1", 2000, genotype="0|1:900"), small("chr1", 3000, tier="check"), large("chr1", 5000, 5100), depth_record("chr2", 10_000, 20_000),
               small("chr1", 7000, "A>" + "C" * 80, tier="check"), small("chr1", 7500, "A" * 20 + ">A"), large("chr1", 9000, 60, "INS", "1/1")]
    mitochondrial = Module("mitoscope", (locus("small_variants", ("chrM", 9, 16_560), decides=["small"]), [
        ModuleResult.finding("mitochondrial_variant", "It is there.", [("chrM", 3242, 3243)], [ModuleResult.variant("chrM", 3243, "A", "G", share=0.21)], reads=20)]))
    run, found = integrate(S1={"records": records, "mosaic": [mosaic("chr1", 1500), mosaic("chr2", 100)], "modules": [never_assessed(), mitochondrial]})
    result = found["S1"]
    assert [*result.of("CLASS", "tier").items()] == [
        ("v1_1000", ("small", "PASS")), ("m1500", ("small", "MOSAIC;check")), ("v1_2000", ("small", "PASS")), ("v1_3000", ("small", "check")), ("sv1_5000", ("structural", "PASS")),
        ("v1_7000", ("structural", "check")), ("v1_7500", ("small", "PASS")), ("sv1_9000", ("structural", "PASS")), ("m100", ("small", "MOSAIC;check")),
        ("depth_DEL_chr2_10000_20000", ("copy_number", "check")), ("mitoscope_1", ("small", "check"))]
    # The callers gave this long insertion no type. An insertion has no end.
    assert [result.records["v1_7000"].get(name) for name in ("SVTYPE", "SVLEN", "END")] == ["INS", "79", None]
    added = result.records["mitoscope_1"]
    assert added["place"] == ("chrM", 3243) and added["alleles"] == ("A", "G") and [added[name] for name in ("SHARE", "EXPECTED_COPIES", "ZYGOSITY", "GT", "why", "FINDINGS", "MODULES")] == [
        "0.21", "many", "mitochondrial", "./.", "module_only", "mitoscope/small_variants/1", "mitoscope/small_variants/same"]
    assert result.metrics["records"] == {"phased": 8, "mosaic": 2, "added": 1} and result.metrics["tiers"] == {"PASS": 5, "check": 4, "MOSAIC;check": 2}
    assert result.records["v1_2000"]["PS"] == "900" and result.records["v1_2000"]["GT"] == "0|1"
    assert json.loads((run.results / "S1/versions.json").read_text())["htslib"] == "1.25"


GENOTYPE = "EXPECTED_COPIES", "GT", "ZYGOSITY", "tier", "why"


def test_a_genotype_has_as_many_copies_as_the_karyotype(integrate):
    here = {"homozygous": "1/1", "heterozygous": "0/1", "one_open": "./1", "phased": "0|1:500", "not_called": "./."}

    def calls(contig, start=20_000):
        return [small(contig, start + number, genotype=genotype, name=name, GENOTYPES=f"deepvariant:{genotype},longcalld:{genotype}".replace(":500", "")) for number, (name, genotype) in enumerate(here.items())]

    _, found = integrate(
        # A man, with one call in the part that chrX shares with chrY
        man={"records": [*calls("chrX"), small("chrX", 5000, genotype="0/1", name="shared")], "karyotype": karyotype("XY")},
        trisomy={"records": calls("chr21"), "karyotype": karyotype(chr21=3)},
        one_x={"records": calls("chrX"), "karyotype": karyotype("X")},
        # A few reads of chrX can look like calls on chrY.
        woman={"records": calls("chrY"), "karyotype": karyotype("XX")},
        unclear={"records": [*calls("chr21"), small("chr1", 100, name="other"), small("chrX", 20_000, name="sex", genotype="1/1", GENOTYPES="deepvariant:1/1,longcalld:1/1")], "karyotype": karyotype("not_confident", chr21=None)},
        no_number={"records": calls("chrUn_1", 100)},
        disagree={"karyotype": karyotype("not_confident", chr21=None), "records": [
            small("chr21", 20_000, genotype="1/1", name="both", GENOTYPES="deepvariant:1/1,longcalld:1|1"), small("chr21", 20_100, genotype="1/1", name="one_copy", GENOTYPES="deepvariant:1/1,longcalld:0/1"),
            small("chr21", 20_200, genotype="1/1", name="not_called", tier="check", GENOTYPES="deepvariant:1/1,longcalld:0/0:LowQual"),
            # longcallD has another allele at this position on both copies. So it does not have this one.
            small("chr21", 20_300, genotype="1/1", name="other_allele", tier="check", GENOTYPES="deepvariant:1/1,longcalld:2/2"),
            large("chr21", 21_000, 21_100, genotype="1/1", name="structural", GENOTYPES="kanpig:1/1,longcalld:1/1")]},
        mitochondrial={"records": calls("chrM", 3000)},
    )
    one_copy = {"homozygous": ("1", "1", "hemizygous", "PASS", None), "heterozygous": ("1", "0/1", "contradiction", "check", "copies"),
                "one_open": ("1", "./1", "contradiction", "check", "copies"), "phased": ("1", "0/1", "contradiction", "check", "copies"), "not_called": ("1", "./.", "unknown", "PASS", None)}
    assert found["man"].of(*GENOTYPE) == {"shared": ("2", "0/1", "heterozygous", "PASS", None)} | one_copy
    assert found["one_x"].of(*GENOTYPE) == one_copy
    assert found["trisomy"].of(*GENOTYPE) == {
        "homozygous": ("3", "1/1/1", "homozygous", "PASS", None), "heterozygous": ("3", "0/1/.", "heterozygous", "PASS", None), "one_open": ("3", "./1/.", "heterozygous", "PASS", None),
        "phased": ("3", "0/1/.", "heterozygous", "PASS", None), "not_called": ("3", "./.", "unknown", "PASS", None)}
    assert found["woman"].of(*GENOTYPE) == {name: ("0", genotype, "contradiction", "check", "copies") for name, genotype in (here | {"phased": "0/1"}).items() if name != "not_called"} | {
        "not_called": ("0", "./.", "unknown", "PASS", None)}
    # Nothing is guessed, and nothing is lowered because of it.
    nothing_known = {name: ("unclear", genotype, "unknown", "PASS", None) for name, genotype in (here | {"phased": "0/1"}).items()}
    nothing_known["homozygous"] = "unclear", "1/1", "no_other_allele", "PASS", None
    assert found["unclear"].of(*GENOTYPE) == {"other": ("2", "0/1", "heterozygous", "PASS", None), "sex": ("unclear", "1/1", "no_other_allele", "PASS", None)} | nothing_known
    assert found["no_number"].of(*GENOTYPE) == nothing_known
    assert {name: record[2:] for name, record in found["mitochondrial"].of(*GENOTYPE).items()} == dict.fromkeys(here, ("mitochondrial", "PASS", None))
    # That there is no other allele is more than one caller can say if another one saw something else.
    assert found["disagree"].of("GT", "ZYGOSITY") == {
        "both": ("1/1", "no_other_allele"), "one_copy": ("1/1", "unknown"), "not_called": ("1/1", "unknown"), "other_allele": ("1/1", "unknown"), "structural": ("1/1", "no_other_allele")}
    # A phase needs two copies. The reader sees that it was there, and why it is gone.
    for sample in ("man", "trisomy", "one_x", "woman", "unclear", "no_number", "mitochondrial"):
        assert [found[sample].records["phased"].get(name) for name in ("PS", "UNPHASED")] == [".", "copies"], sample
    assert found["unclear"].findings["copies"] == [{"name": "chr1", "copies": 2}, {"name": "chr2", "copies": 2}, {"name": "chr21", "copies": None}, {"name": "chrX", "copies": None},
                                                   {"name": "chrY", "copies": None}, {"name": "pseudoautosomal", "copies": None}]


def test_a_variant_in_a_deletion_is_on_one_copy(integrate):
    def inside(start, suffix, **options):
        return [small("chr1", start + 100, "A>G", "1/1", name=f"all_{suffix}", **options), small("chr1", start + 200, "A>G", "0/1", name=f"some_{suffix}", **options),
                small("chr1", start + 300, "A>G", "./1", name=f"open_{suffix}", **options), small("chr1", start + 400, "A>G", "0/1", "check", name=f"weak_{suffix}", **options)]

    sure, unsure = large("chr1", 10_000, 12_000, name="sure"), large("chr1", 20_000, 22_000, tier="check", name="unsure")
    both, more = large("chr1", 30_000, 32_000, genotype="1/1", name="both"), large("chr1", 40_000, 42_000, "DUP", name="more")
    records = [
        sure, *inside(10_000, "sure"), unsure, *inside(20_000, "unsure"), both, *inside(30_000, "both")[:2], more, *inside(40_000, "more"),
        # At the edges: the last deleted base is 12,000, and an insertion before the first one is not inside.
        small("chr1", 12_000, "A>G", "1/1", name="last"), small("chr1", 12_001, "A>G", "1/1", name="after"), small("chr1", 10_000, "A>AT", "1/1", name="before"), small("chr1", 11_990, "A" * 20 + ">A", "1/1", name="across"),
        # A shorter deletion inside, on the other copy. The reads with the long one count against it.
        large("chr1", 10_700, 10_800, name="short"), large("chr1", 10_850, 10_950, genotype="1/1", name="short_everywhere"),
        # Only the read depth shows this deletion, so nobody knows whether one copy is left, but there cannot be two.
        depth_record("chr2", 10_000, 20_000), small("chr2", 15_000, "A>G", "1/1", name="all_depth"), small("chr2", 15_100, "A>G", "0/1", name="some_depth"),
        # Two records of one event do not contain each other.
        large("chr2", 30_000, 40_000, name="reads", SAME_EVENT="depth_DEL_chr2_30100_39000"), depth_record("chr2", 30_100, 39_000, tier="PASS", ERROR_MODES="read_depth,read_signatures", SAME_EVENT="reads"),
        small("chr2", 35_000, "A>G", "1/1", name="all_twice"),
        # An insertion that is a second copy of the bases beside it is a duplication of them, wherever in them it is.
        large("chr2", 42_500, 0, "INS", name="copy", SVLEN=1000, DUPLICATED="42001,43000"), *(small("chr2", 42_000 + number, name=f"copied_{number}") for number in (0, 1, 499, 501, 1000, 1001)),
        large("chr2", 44_500, 0, "INS", name="new_bases", SVLEN=1000), small("chr2", 44_501, name="beside_new_bases"),
    ]
    _, found = integrate(S1={"records": records, "mosaic": [mosaic("chr1", 11_000)]}, trisomy={"karyotype": karyotype(chr21=3), "records": [
        large("chr21", 1000, 5000, name="one"), small("chr21", 2000, "A>G", "1/1", name="all"), small("chr21", 3000, "A>G", "0/1", name="some")]})
    result = found["S1"]
    fields = result.of("ZYGOSITY", "tier", "why", "IN_DELETION", "IN_DUPLICATION")
    weak = ("heterozygous", "check", "one_error_mode")
    assert {name: found for name, found in fields.items() if name.endswith("_sure")} == {
        "all_sure": ("hemizygous", "PASS", None, "sure", None), "some_sure": ("contradiction", "check", "deletion", "sure", None), "open_sure": ("contradiction", "check", "deletion", "sure", None),
        "weak_sure": ("contradiction", "check", "one_error_mode,deletion", "sure", None)}
    # A deletion that nobody is sure about must not hide anything.
    assert {name: found for name, found in fields.items() if name.endswith("_unsure")} == {
        "all_unsure": ("homozygous_or_hemizygous", "PASS", None, "unsure", None), "some_unsure": ("heterozygous", "PASS", None, "unsure", None), "open_unsure": ("heterozygous", "PASS", None, "unsure", None),
        "weak_unsure": (*weak, "unsure", None)}
    assert {fields[f"{name}_both"] for name in ("all", "some")} == {("contradiction", "check", "deletion", "both", None)}
    assert [fields[f"{name}_more"] for name in ("all", "some")] == [("homozygous", "PASS", None, None, "more"), ("heterozygous", "PASS", None, None, "more")]
    assert [fields[name][0] for name in ("last", "after", "before", "across")] == ["hemizygous", "homozygous", "homozygous", "homozygous"]
    assert fields["short"] == ("heterozygous", "PASS", None, "sure", None) and fields["short_everywhere"][:3] == ("hemizygous", "PASS", None)
    assert fields["all_depth"] == ("homozygous_or_hemizygous", "PASS", None, "depth_DEL_chr2_10000_20000", None) and fields["some_depth"][:3] == ("heterozygous", "PASS", None)
    assert fields["reads"][3] is None and fields["depth_DEL_chr2_30100_39000"][3] is None and fields["all_twice"][0] == "hemizygous"
    assert fields["m11000"][:4] == ("mosaic", "MOSAIC;check", "mosaic", "sure")
    assert {name: found[4] for name, found in fields.items() if "cop" in name or "new_bases" in name} == {
        **dict.fromkeys(("copied_1", "copied_499", "copied_501", "copied_1000"), "copy"), **dict.fromkeys(("copy", "copied_0", "copied_1001", "new_bases", "beside_new_bases"))}
    # A deletion never changes a genotype. The reader sees what speaks against it, and for it: the calls that would pass without it. Few of them change nothing.
    assert result.records["all_sure"]["GT"] == "1/1" and [fields[name][1] for name in ("sure", "unsure", "both", "more")] == ["PASS", "check", "PASS", "PASS"]
    said = {name: found for name, found in result.of("CALLS_AGAINST", "CALLS_FOR").items() if found != (None, None)}
    assert said == {"sure": ("2", "2"), "unsure": ("2", "1"), "both": ("2", "0"), "short": ("0", "0"), "short_everywhere": ("0", "0"), "depth_DEL_chr2_10000_20000": ("1", "1"),
                    "reads": ("0", "1"), "depth_DEL_chr2_30100_39000": ("0", "1")}
    assert {name: zygosity for name, (zygosity, *_) in found["trisomy"].of("ZYGOSITY").items()} == {"one": "heterozygous", "all": "homozygous", "some": "heterozygous"}


FOUND = ModuleResult.finding


def test_a_module_decides_in_its_own_loci_and_nowhere_else(integrate):
    whole = [("chr1", 0, 100_000), ("chr2", 0, 50_000)]
    modules = [
        never_assessed(),
        # The regions of these two are whole chromosomes, and they decide nothing.
        Module("homozygosity", (locus("chr1", whole[0]), [FOUND("same_copies", "Both copies are the same.", [("chr1", 0, 90_000)])]), (locus("chr2", whole[1]), "gate_failed", "There are too few variants.")),
        Module("severus", (locus("inversions", *whole), []), (locus("translocations", *whole), [])),
        Module("parakit", (locus("known_variants", ("chr1", 30_000, 33_000), decides=["small"]), [FOUND("known_variant", "518T>A is there.", [("chr1", 31_000, 31_001)])]),
               (locus("fusions", ("chr1", 30_000, 33_000), decides=["structural", "copy_number"]), [])),
        Module("repeats", (locus("HD_HTT", ("chr1", 40_000, 40_060), decides=["small", "structural"]), []), (locus("FRDA", ("chr2", 10_000, 10_060), decides=["small", "structural"]), "switched_off", "It is off."),
               (locus("DM1", ("chr2", 20_000, 20_060), decides=["small", "structural"]), "gate_failed", "No read covers it.")),
    ]
    records = [
        small("chr1", 1000, name="far"), small("chr1", 31_000, name="in_parakit"), large("chr1", 31_500, 31_900, "INV", name="sv_in_parakit"), large("chr1", 29_000, 34_000, "INV", name="sv_over_parakit"),
        large("chr1", 32_500, 34_000, "INV", name="sv_into_parakit"), depth_record("chr1", 32_000, 37_000, "DUP", tier="PASS", ERROR_MODES="read_depth,read_signatures"),
        small("chr1", 30_000, name="base_before"), small("chr1", 30_001, name="first_base"), small("chr1", 33_000, name="last_base"), small("chr1", 33_001, name="base_after"),
        small("chr1", 40_030, "A>ACAGCAG", name="in_repeat"), small("chr2", 10_030, name="in_repeat_off"), small("chr2", 20_030, name="in_repeat_failed"), small("chr1", 40_020, tier="check", name="weak"),
        small("chr1", 82_000, name="in_never"), large("chr1", 70_000, 95_000, "INV", name="sv_over_never"), large("chr1", 84_000, 95_000, "INV", tier="check", name="sv_into_never"),
        large("chr2", 45_000, 0, "BND", alt="N]chr1:83000]", name="join_into_never"),
        # The insertion is in front of the locus, and its bases are a second copy of a part of it.
        large("chr1", 29_000, 0, "INS", name="copy_of_parakit", SVLEN=3000, DUPLICATED="29001,32000"),
    ]
    _, found = integrate(S1={"records": records, "modules": modules})
    result = found["S1"]
    assert result.of("tier", "why", "MODULES") == {
        "far": ("PASS", None, None),
        "base_before": ("PASS", None, None), "first_base": ("check", "module", "parakit/known_variants/finding"), "in_parakit": ("check", "module", "parakit/known_variants/finding"),
        "last_base": ("check", "module", "parakit/known_variants/finding"), "base_after": ("PASS", None, None),
        "sv_in_parakit": ("check", "module", "parakit/fusions/no_finding"), "sv_into_parakit": ("check", "module", "parakit/fusions/no_finding"),
        "depth_DUP_chr1_32000_37000": ("check", "module", "parakit/fusions/no_finding"),
        "copy_of_parakit": ("check", "module", "parakit/fusions/no_finding"),
        # Both ends are outside of the locus, where the callers can be believed.
        "sv_over_parakit": ("PASS", None, "parakit/fusions/no_finding"),
        "in_repeat": ("check", "module", "repeats/HD_HTT/no_finding"), "weak": ("check", "one_error_mode,module", "repeats/HD_HTT/no_finding"),
        # The callers are not better there because the module did not run, or could not judge this sample.
        "in_repeat_off": ("check", "module", "repeats/FRDA/not_assessed"), "in_repeat_failed": ("check", "module", "repeats/DM1/not_assessed"),
        "in_never": ("check", "never_assessed", "never_assessed/GENE_C/not_assessed"), "sv_over_never": ("check", "never_assessed", "never_assessed/GENE_C/not_assessed"),
        "sv_into_never": ("check", "one_error_mode,never_assessed", "never_assessed/GENE_C/not_assessed"), "join_into_never": ("check", "never_assessed", "never_assessed/GENE_C/not_assessed"),
    }
    assert result.records["in_parakit"]["GT"] == "0/1", "The reader sees what the callers found"
    assert [row["source"] for row in result.unanswered if row["question"] == "homozygosity"] == ["homozygosity/chr2"]


def test_a_finding_about_a_variant_is_linked_with_its_records(integrate):
    def variant(*place, records=(), **options):
        return ModuleResult.variant(*place, records=records, **options)

    chrm = "chrM", 9, 16_560
    modules = [
        Module("mitoscope", (locus("small_variants", chrm, decides=["small"]), [
            FOUND("mitochondrial_variant", "It is everywhere.", [("chrM", 72, 73)], [variant("chrM", 73, "A", "G", share=0.99)]), FOUND("mitochondrial_variant", "It is rare.", [], [variant("chrM", 3243, "A", "G", share=0.2)])]),
            (locus("large_deletions", chrm, decides=["structural"]), [FOUND("mitochondrial_deletion", "It is long.", [("chrM", 8469, 13_446)], [variant("chrM", 8469, "N", "<DEL>", type="DEL", end=13_446, share=0.3)])]),
            limitations=["The share is that of the sequenced tissue."]),
        Module("severus", (locus("inversions", ("chr1", 0, 100_000)), [
            FOUND("inversion", "Both have it.", [("chr1", 5000, 9000)], [variant("chr1", 5003, "N", "<INV>", type="INV", end=9001, records=["known", "known_too"])]),
            FOUND("inversion", "Only Severus has it.", [("chr1", 20_000, 26_000)], [variant("chr1", 20_000, "N", "<INV>", type="INV", end=26_000)]),
            FOUND("complex_rearrangement", "It has two junctions.", [], [variant("chr1", 5003, "N", "<INV>", type="INV", end=9001, records=["known"]), variant("chr1", 60_000, "N", "N[chr2:7000[", type="BND")])])),
        Module("locityper", (locus("HLA-A", ("chr1", 50_000, 52_000)), [FOUND("panel_haplotypes", "These two fit best.", haplotypes=["A", "B"])]), limitations=["It never says that no haplotype fits."]),
        Module("empty", (locus("nothing"), [])),
    ]
    records = [large("chr1", 5000, 9000, "INV", name="known"), large("chr1", 5010, 8990, "INV", name="known_too", tier="check"), small("chrM", 73, name="also_called", tier="check"), small("chrM", 3243, "A>T", name="other")]
    _, found = integrate(S1={"records": records, "mosaic": [mosaic("chrM", 73, "A>G")], "modules": modules})
    result = found["S1"]
    assert result.of("FINDINGS", "tier", "why", "SHARE") == {
        "known": ("severus/inversions/1,severus/inversions/3", "PASS", None, None), "known_too": ("severus/inversions/1", "check", "one_error_mode", None),
        "severus_1": ("severus/inversions/2", "check", "module_only", None), "severus_2": ("severus/inversions/3", "check", "module_only", None),
        # The same variant can be in both callsets.
        "also_called": ("mitoscope/small_variants/1", "check", "one_error_mode", None), "m73": ("mitoscope/small_variants/1", "MOSAIC;check", "mosaic", None), "other": (None, "check", "module", None),
        "mitoscope_1": ("mitoscope/small_variants/2", "check", "module_only", "0.2"), "mitoscope_2": ("mitoscope/large_deletions/1", "check", "module_only", "0.3")}
    assert result.records["also_called"]["MODULES"] == "mitoscope/small_variants/same" and result.records["other"]["MODULES"] == "mitoscope/small_variants/finding"
    assert [result.records["mitoscope_2"][name] for name in ("CLASS", "SVTYPE", "END", "SVLEN", "CALLERS")] == ["structural", "DEL", "13446", "-4977", "mitoscope"]
    assert result.records["severus_2"]["alleles"] == ("N", "N[chr2:7000[") and result.records["severus_2"]["SVTYPE"] == "BND"
    # A finding that is no variant is only in this file, with what its module can never tell.
    modules = {module["module"]: module for module in result.findings["modules"]}
    assert [*modules] == ["empty", "locityper", "mitoscope", "severus"] and modules["locityper"]["limitations"] == ["It never says that no haplotype fits."]
    finding, = modules["locityper"]["loci"][0]["findings"]
    assert finding == {"id": "locityper/HLA-A/1", "kind": "panel_haplotypes", "summary": "These two fit best.", "regions": [], "details": {"haplotypes": ["A", "B"]}, "records": [], "confirm": ["not_validated"]}


def test_a_place_that_nobody_judged_never_looks_like_one_without_a_variant(integrate):
    holes = [("chr1", 12_000, 13_000, 5, 9), ("chr1", 13_000, 13_500, 1, 0), ("chr1", 13_500, 14_000, 2, 0), ("chr1", 60_000, 61_000, None, None), ("chr1", 99_000, 100_000, None, None),
             ("chr21", 9_000, 21_000, 3, 4), ("chr2", 5000, 6000, 20, 20), ("chr2", 6000, 7000, 19, 20), ("chrY", 0, 10_000, None, None), ("chrY", 12_000, 50_000, 1, 0)]
    conflict = {"MERGE": "conflict", "CALLERS": "deepvariant,longcalld"}
    records = [
        small("chr1", 42_000, tier="check", **conflict, REGION="r1"), small("chr1", 42_050, "AC>A", tier="check", **conflict, REGION="r1"), small("chr1", 45_000, tier="check", MERGE="not_compared", REGION="r2"),
        large("chr1", 47_000, 47_500, tier="check", MERGE="conflict"), small("chr1", 48_000, tier="check"), small("chr1", 49_000, **conflict, REGION="r3"),
    ]
    modules = [never_assessed(), Module("parakit", (locus("known_variants", ("chr2", 30_000, 33_000), decides=["small"]), "gate_failed", "Too few reads.")),
               Module("modkit", (locus("SNURF", ("chr2", 40_000, 41_000), genes=["GENE_D"]), "switched_off", "It is for research only."), (locus("KCNQ1", ("chr2", 45_000, 46_000)), [])),
               Module("mitoscope", (locus("small_variants", ("chrM", 9, 16_560), decides=["small"]), []), (locus("large_deletions", ("chrM", 9, 16_560), decides=["structural"]), "gate_failed", "Few reads."))]
    depth = cnvs([("chr1", 0, 30_000, None), ("chr1", 35_000, 100_000, None), ("chr2", 0, 50_000, "Its depth is unclear."), ("chrX", 0, 50_000, None), ("chrY", 0, 50_000, "There is no copy.")])
    genes = [*GENES, ("chr2", 29_000, 33_500, "GENE_D"), ("chr2", 1000, 2000, "GENE_E"), ("chrUn_1", 100, 200, "GENE_U")]
    _, found = integrate(genes=genes, S1={"gvcf": gvcf(holes), "records": records, "modules": modules, "cnvs": depth, "blocks": files.blocks(("chr1", 5000, 15_000), ("chr1", 40_000, 90_000))})
    result = found["S1"]
    assert result.gaps("small") == [
        (12_000, 13_000, "low_quality"), (13_000, 14_000, "no_usable_reads"), (41_999, 42_051, "conflict"), (44_999, 45_000, "not_compared"), (60_000, 61_000, "no_sequence"), (80_000, 85_000, "never_assessed"),
        (99_000, 100_000, "no_sequence")]
    # A call with little support is an answer. A conflict that the graph has settled is none either.
    assert result.gaps("structural") == [(13_000, 14_000, "no_usable_reads"), (47_000, 47_500, "conflict"), (60_000, 61_000, "no_sequence"), (80_000, 85_000, "never_assessed"), (99_000, 100_000, "no_sequence")]
    assert result.gaps("copy_number") == [(30_000, 35_000, "not_judged"), (80_000, 85_000, "never_assessed")]
    assert result.gaps("phase") == [(0, 5000, "no_block"), (15_000, 40_000, "no_block"), (90_000, 100_000, "no_block")]
    # 20 is the smallest quality that is good enough here.
    assert result.gaps("small", "chr2") == [(6000, 7000, "low_quality"), (30_000, 33_000, "module_not_assessed")] and result.gaps("modkit", "chr2") == [(40_000, 41_000, "module_not_assessed")]
    # No caller judged this chromosome, or was even started for that one.
    assert result.gaps("copy_number", "chr2") == [(0, 50_000, "not_judged")] and result.gaps("copy_number", "chr21") == [(0, 50_000, "not_judged")]
    texts = {(row["contig"], row["question"], row["start"]): row["text"] for row in result.unanswered}
    assert texts["chr2", "copy_number", "0"] == "No caller of copy-number variants judged it. qdnaseq: Its depth is unclear. spectre: It is switched off."
    assert texts["chr2", "small", "30000"] == "Too few reads." and texts["chr2", "modkit", "40000"] == "It is for research only."
    # A woman has no chrY, and that is the only reason which counts there. chrX has its first part twice in everybody.
    assert {question: result.gaps(question, "chrY") for question in ("small", "structural", "copy_number")} == {
        "small": [(0, 10_000, "no_sequence"), (10_000, 50_000, "no_copy")], "structural": [(0, 10_000, "no_sequence"), (10_000, 50_000, "no_copy")],
        "copy_number": [(0, 50_000, "not_judged"), (10_000, 50_000, "no_copy")]}
    assert result.gaps("phase", "chrY") == [(0, 10_000, "no_block"), (10_000, 50_000, "not_two_copies")] and result.gaps("copies", "chrY") == []
    # The callers of the nuclear genome do not look at chrM. A module does, apart from the ends.
    assert result.gaps("small", "chrM") == [(0, 9, "no_caller"), (16_560, 16_569, "no_caller")] and result.gaps("structural", "chrM") == [(0, 16_569, "not_measured"), (9, 16_560, "module_not_assessed")]
    assert result.gaps("small", "chrUn_1") == [(0, 1000, "no_caller")] and result.gaps("copies", "chrUn_1") == [(0, 1000, "copies_unclear")]

    looked_at = {name: tuple(row[column] for column in ("copies", "small", "small_share", "small_exon_share", "small_reasons")) for name, row in result.genes.items()}
    assert looked_at == {
        # 2,000 of its 10,000 bases have no answer. Its exons have 10,000 to 12,000 and 19,000 to 20,000, so all of them have one.
        "GENE_A": ("2", "partly", "0.8", "1", "low_quality,no_usable_reads"), "GENE_B": ("2", "partly", "0.9947", ".", "conflict,not_compared"), "GENE_C": ("2", "no", "0", ".", "never_assessed"),
        "GENE_D": ("2", "partly", "0.3333", ".", "module_not_assessed"), "GENE_E": ("2", "yes", "1", ".", "."), "GENE_21": ("2", "no", "0", ".", "low_quality"),
        "GENE_P": ("2", "yes", "1", ".", "."), "GENE_X": ("2", "yes", "1", ".", "."), "GENE_Y": ("0", "no", "0", ".", "no_copy"), "MT-A": ("many", "yes", "1", ".", "."),
        "GENE_U": ("unclear", "no", "0", ".", "no_caller")}
    others = {name: tuple(row[column] for column in ("structural", "structural_reasons", "copy_number", "copy_number_reasons", "phase", "modules")) for name, row in result.genes.items()}
    assert others["GENE_A"] == ("partly", "no_usable_reads", "yes", ".", "complete", ".") and others["GENE_C"] == ("no", "never_assessed", "no", "never_assessed", "complete", "never_assessed/GENE_C/not_assessed")
    assert others["GENE_D"] == ("yes", ".", "no", "not_judged", "complete", "modkit/SNURF/not_assessed,parakit/known_variants/not_assessed")
    assert others["MT-A"] == ("no", "module_not_assessed,not_measured", "no", "not_judged", "not_two_copies", "mitoscope/small_variants/no_finding,mitoscope/large_deletions/not_assessed")
    assert [*result.genes["GENE_A"]] == [*GENE_COLUMNS]


def test_a_man_and_a_sample_without_any_call(integrate):
    without_reads = gvcf([(name, 0, files.CONTIGS[name], 1, 0) for name in files.CALLED])
    _, found = integrate(man={"karyotype": karyotype("XY")}, empty={
        "gvcf": without_reads, "karyotype": karyotype("not_confident", **dict.fromkeys(files.CALLED)), "blocks": files.blocks(), "cnvs": cnvs([], ("cnvpytor", "qdnaseq", "spectre"))})
    genes = found["man"].genes
    # A part of this gene is in the region that chrX shares with chrY.
    assert [genes[name]["copies"] for name in ("GENE_A", "GENE_P", "GENE_X", "GENE_Y")] == ["2", "unclear", "1", "1"] and genes["GENE_X"]["phase"] == "not_two_copies"
    assert found["man"].gaps("phase", "chrX") == [(0, 10_000, "no_block"), (10_000, 50_000, "not_two_copies")]
    empty = found["empty"]
    assert empty.records == {} and empty.gaps("small", "chrX") == [(0, 50_000, "no_usable_reads")] and {row["copy_number"] for row in empty.genes.values()} == {"no"} and {row["copies"] for row in empty.genes.values()} == {"unclear", "many"}
    assert empty.gaps("copies") == [(0, 100_000, "copies_unclear")] and empty.gaps("phase") == [(0, 100_000, "not_two_copies")]
    assert [entry["caller"] for entry in empty.findings["callers_not_run"]] == ["cnvpytor", "qdnaseq", "spectre"]


def test_the_quality_of_every_kind_of_record_counts(integrate):
    """The gVCF file of DeepVariant has blocks, variants, genotypes without an answer, and records that overlap."""
    header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=2000>\n##contig=<ID=chr2,length=50>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    rows = [
        ("chr1", 101, "A", "<*>", "END=200", "GT:GQ:MIN_DP:PL", "0/0:50:30:0,1,2"),
        ("chr1", 201, "ACGTACGTAC", "A,<*>", ".", "GT:GQ:DP:AD:VAF:PL", "0/1:40:30:15,15,0:0.5,0:1,2,3"),
        ("chr1", 205, "A", "G,<*>", ".", "GT:GQ:DP:AD:VAF:PL", "./.:3:30:15,15,0:0.5,0:1,2,3"),  # Inside of the deletion before, which has an answer
        ("chr1", 211, "A", "G,<*>", ".", "GT:GQ:DP:AD:VAF:PL", "./.:45:30:15,15,0:0.5,0:1,2,3"),
        ("chr1", 212, "A", "G,<*>", ".", "GT:GQ:DP:AD:VAF:PL", "1/1:19:30:0,30,0:1,0:1,2,3"),
        ("chr1", 213, "A", "<*>", "END=2000", "GT:GQ:MIN_DP:PL", "0/0:20:30:0,1,2"),
        ("chr2", 1, "A", "<*>", "END=50", "GT:GQ:MIN_DP:PL", "0/0:1:0:0,0,0"),
    ]
    text = header + "".join("\t".join(map(str, (contig, position, ".", ref, alt, "0", ".", info, keys, values))) + "\n" for contig, position, ref, alt, info, keys, values in rows)
    _, found = integrate(S1={"gvcf": files.compressed(text), "modules": [Module("empty", (locus("nothing"), []))]})
    assert found["S1"].gaps("small")[:2] == [(0, 100, "no_sequence"), (210, 212, "low_quality")]


def test_the_ordinary_deletions_of_a_genome_hide_nothing(integrate):
    """Every genome has about three deletions in each megabase, and callers add wrong ones. The calls here come from two copies of a chromosome, so all of them are right."""
    source, length = random.Random(3), 30_000_000
    deleted = [[], []]  # On each of the two copies
    records, expected = [], {}
    for number in range(90):
        start = 300_000 * number + source.randrange(100_000, 200_000)
        end = start + int(50 * 120 ** source.random())
        copies = source.choice([[0], [1], [0, 1]])
        for copy in copies:
            deleted[copy].append((start, end))
        tier = source.choice(["PASS", "check"])
        records.append(large("chr1", start, end, genotype="1/1" if len(copies) == 2 else "0/1", tier=tier, name=f"del{number}"))
        expected[f"del{number}"] = ("homozygous" if len(copies) == 2 else "heterozygous", tier)
        for position in range(start - 2000, end + 2000, 150):
            has = [copy for copy in source.choice([[0], [1], [0, 1]]) if not any(first < position <= last for first, last in deleted[copy][-1:])]
            there = [copy for copy in (0, 1) if not any(first < position <= last for first, last in deleted[copy][-1:])]
            if has:
                name = f"v{position}"
                records.append(small("chr1", position, genotype="1/1" if has == there else "0/1", name=name))
                alone = "hemizygous" if tier == "PASS" else "homozygous_or_hemizygous"
                expected[name] = (("heterozygous" if has != there else "homozygous" if len(there) == 2 else alone), "PASS")
    # Two wrong deletions, as Sniffles2 finds some of 1 Mb, and one that the read depth shows. They contain a tenth of everything else.
    wrong = [large("chr1", 5_000_000, 6_000_000, tier="check", name="wrong"), depth_record("chr1", 20_000_000, 22_000_000)]
    _, found = integrate(genes=GENES[:3], S1={"records": [*records, *wrong], "contigs": {"chr1": length}})
    result = found["S1"]
    assert sum(zygosity == "hemizygous" for zygosity, _ in expected.values()) > 100 and len(records) > 2000
    assert {name: tier for name, (tier,) in result.of("tier").items() if name in expected} == {name: tier for name, (_, tier) in expected.items()}
    inside = {name for name, (deletion,) in result.of("IN_DELETION").items() if deletion and {*deletion.split(",")} & {"wrong", "depth_DEL_chr1_20000000_22000000"}}
    zygosity = {name: found for name, (found,) in result.of("ZYGOSITY").items() if name in expected}
    assert {name: found for name, found in zygosity.items() if name not in inside} == {name: found for name, (found, _) in expected.items() if name not in inside}
    # Inside of a wrong deletion, only the calls on every copy become uncertain.
    assert {zygosity[name] for name in inside if expected[name][0] == "homozygous"} == {"homozygous_or_hemizygous"} and {zygosity[name] for name in inside if expected[name][0] == "heterozygous"} == {"heterozygous"}
    assert int(result.records["wrong"]["CALLS_AGAINST"]) > 20


def test_a_deletion_lowers_other_calls_only_if_it_passes_in_the_end(integrate):
    """What makes a deletion uncertain can come from the integration itself: the karyotype, a module, or the calls inside."""
    def inside(contig, start, name):
        return [small(contig, start + 1000, genotype="1/1", name=f"all_{name}"), small(contig, start + 2000, name=f"some_{name}")]

    fusions = Module("parakit", (locus("fusions", ("chr2", 30_000, 40_000), decides=["structural", "copy_number"]), []))
    against = [small("chr1", 60_000 + 100 * number, name=f"against{number}") for number in range(1, 31)]
    few = [small("chr21", 10_000 + 100 * number, genotype="1/1", name=f"fits{number}") for number in range(1, 9)] + [small("chr21", 11_000 + 100 * number, name=f"wrong{number}") for number in range(1, 5)]
    gone = [small("chr21", 30_000 + 100 * number, genotype="1/1", name=f"gone{number}") for number in range(1, 4)]
    _, found = integrate(man={"karyotype": karyotype("XY"), "modules": [never_assessed(), fusions], "records": [
        large("chrX", 20_000, 30_000, name="on_one_copy"), *inside("chrX", 20_000, "x"), large("chr1", 70_000, 81_000, name="into_never"), *inside("chr1", 70_000, "never"),
        large("chr2", 35_000, 45_000, name="into_module"), *inside("chr2", 41_000, "module"), large("chr1", 60_000, 64_000, name="contradicted"), *against,
        large("chr21", 10_000, 12_000, name="supported"), *few, large("chr21", 30_000, 31_000, genotype="1/1", name="all_gone"), *gone, large("chr21", 30_500, 30_600, name="shorter"),
        large("chr1", 1000, 9000, genotype="1/1", name="outer"), large("chr1", 2000, 8000, name="inner"), *inside("chr1", 5000, "inner"),
        # The read depth shows a part of the deletion of both copies, and says nothing about their number. So it does not contradict it, and still counts for the calls inside.
        large("chr2", 1000, 20_000, genotype="1/1", name="both_gone"), depth_record("chr2", 2000, 19_000, tier="PASS", ERROR_MODES="read_depth,read_signatures"), small("chr2", 5000, genotype="1/1", name="in_both")]})
    result = found["man"]
    tiers = result.of("tier", "why")
    assert {name: tiers[name] for name in ("on_one_copy", "into_never", "into_module", "contradicted", "supported", "all_gone")} == {
        "on_one_copy": ("check", "copies"), "into_never": ("check", "never_assessed"), "into_module": ("check", "module"), "contradicted": ("check", "calls_against"),
        # A third of the calls inside do not fit, which is not more than wrong calls explain.
        "supported": ("PASS", None), "all_gone": ("check", "calls_against")}
    fields = result.of("ZYGOSITY", "tier", "why")
    assert fields["all_x"] == ("hemizygous", "PASS", None) and fields["some_x"] == ("contradiction", "check", "copies")
    for name in ("never", "module"):
        assert fields[f"all_{name}"] == ("homozygous_or_hemizygous", "PASS", None) and fields[f"some_{name}"] == ("heterozygous", "PASS", None), name
    assert {fields[f"against{number}"] for number in range(1, 31)} == {("heterozygous", "PASS", None)}
    assert {fields[f"fits{number}"] for number in range(1, 9)} == {("hemizygous", "PASS", None)} and {fields[f"wrong{number}"] for number in range(1, 5)} == {("contradiction", "check", "deletion")}
    assert {fields[f"gone{number}"] for number in range(1, 4)} == {("homozygous_or_hemizygous", "PASS", None)} and fields["shorter"][1:] == ("PASS", None)
    # The outer deletion passes, so the inner one does not, and only the outer one says something about the calls inside of both.
    assert tiers["both_gone"] == tiers["depth_DEL_chr2_2000_19000"] == ("PASS", None) and fields["in_both"][0] == "contradiction"
    assert result.metrics["tiers"]["PASS"] == sum(tier == "PASS" for tier, _ in tiers.values())
    assert tiers["outer"] == ("PASS", None) and tiers["inner"] == ("check", "deletion") and fields["all_inner"] == ("contradiction", "check", "deletion")


def test_ends_in_a_repeated_sequence_are_for_the_module_and_far_ones_are_not(integrate):
    """The two modules of CYP21A2 and its pseudogene are chr6:31,980,532-32,046,127. A deletion of one of them has its ends at the same place of both, and usually about 32,700 bases."""
    def deletion(name, start, end, **options):
        return large("chr1", start - 31_970_000, end - 31_970_000, name=name, **options)

    def fusions(*judgment):
        return Module("parakit", (locus("fusions", ("chr1", 10_531, 76_127), decides=["structural", "copy_number"]), *judgment))

    cases = [deletion("of_the_whole_gene", 32_010_500, 32_043_200), deletion("into_the_gene", 32_006_500, 32_039_200), deletion("one_end", 32_040_000, 32_065_000), deletion("over_both", 31_975_000, 32_060_000),
             # The callers can place an end this far from the real one.
             deletion("just_outside", 31_980_131, 32_046_527), deletion("beyond", 31_979_931, 32_046_727)]
    repeats = Module("repeats", (locus("HD_HTT", ("chr2", 40_000, 40_030), decides=["small", "structural"]), []), (locus("two", ("chr2", 10_000, 10_060), ("chr2", 12_000, 12_060), decides=["structural"]), []))
    around = [small("chr2", 39_990, "A" * 46 + ">A", name="over_all"), small("chr2", 39_990, "A" * 91 + ">A", name="shorter_repeat"), large("chr2", 39_600, 80, "INS", name="insertion_near"),
              large("chr2", 39_400, 80, "INS", name="insertion_far"), small("chr2", 39_990, name="small_near"), large("chr2", 11_000, 14_000, name="over_the_second"), large("chr2", 10_030, 14_000, name="from_the_first")]
    _, found = integrate(none={"records": [*cases, *around], "modules": [fusions([]), repeats]}, no_answer={"records": cases, "modules": [fusions("gate_failed", "Too few reads.")]})
    for sample, answer in (("none", "no_finding"), ("no_answer", "not_assessed")):
        said = f"parakit/fusions/{answer}"
        judged = found[sample].of("tier", "why", "MODULES")
        assert {name: judged[name] for name in ("of_the_whole_gene", "into_the_gene", "one_end", "just_outside")} == dict.fromkeys(("of_the_whole_gene", "into_the_gene", "one_end", "just_outside"), ("check", "module", said))
        assert judged["over_both"] == judged["beyond"] == ("PASS", None, said)
    near = found["none"].of("tier", "why", "MODULES")
    decided = "check", "module", "repeats/HD_HTT/no_finding"
    assert {name: near[name] for name in ("over_all", "shorter_repeat", "insertion_near", "insertion_far", "small_near")} == {
        "over_all": decided, "shorter_repeat": decided, "insertion_near": decided, "insertion_far": ("PASS", None, None), "small_near": ("PASS", None, None)}
    assert near["over_the_second"] == ("PASS", None, "repeats/two/no_finding") and near["from_the_first"] == ("check", "module", "repeats/two/no_finding")


def test_the_mark_for_another_method_has_a_rule_and_a_reason(integrate):
    def rule(name, **conditions):
        return {"name": name, "reason": f"The reason of {name}.", **conditions}

    rules = [rule("long", classes=["structural", "copy_number"]), rule("unsure", tiers=["check"]), rule("long_and_unsure", classes=["structural"], tiers=["check"]),
             rule("mosaic", why_check=["mosaic", "module_only"]), rule("repeat", modules=["repeats"]), rule("never", why_check=["never_assessed"])]
    repeats = Module("repeats", (locus("HD_HTT", ("chr2", 40_000, 40_060), decides=["small", "structural"]), [
        FOUND("repeat_length", "It is long."), FOUND("insertion", "It is there.", [], [ModuleResult.variant("chr2", 40_000, "N", "N" + "CAG" * 30)])]))
    inversions = Module("severus", (locus("inversions", ("chr1", 0, 100_000)), [FOUND("inversion", "It is there.", [], [ModuleResult.variant("chr1", 5000, "N", "<INV>", type="INV", end=9000, records=["long"])])]))
    records = [small("chr1", 1000, name="sure"), small("chr1", 1100, tier="check", name="unsure"), large("chr1", 5000, 9000, "INV", name="long"), large("chr1", 20_000, 21_000, tier="check", name="long_and_unsure")]
    _, found = integrate(parameters=PARAMETERS | {"confirm": rules}, S1={"records": records, "mosaic": [mosaic("chr1", 1200)], "modules": [never_assessed(), repeats, inversions]})
    result = found["S1"]
    assert {name: confirm for name, (confirm,) in result.of("CONFIRM").items()} == {
        "sure": None, "unsure": "unsure", "long": "long", "long_and_unsure": "long,unsure,long_and_unsure", "m1200": "unsure,mosaic", "repeats_1": "long,unsure,long_and_unsure,mosaic"}
    marks = {finding["id"]: finding["confirm"] for module in result.findings["modules"] for part in module["loci"] for finding in part["findings"] or ()}
    assert marks == {"repeats/HD_HTT/1": ["repeat"], "repeats/HD_HTT/2": ["repeat"], "severus/inversions/1": []}
    counted = {entry["name"]: (entry["records"], entry["findings"]) for entry in result.findings["confirmation_rules"]}
    # A rule that applied to nothing is still there, so a reader knows that somebody asked.
    assert counted == {"long": (3, 0), "unsure": (4, 0), "long_and_unsure": (2, 0), "mosaic": (2, 0), "repeat": (0, 2), "never": (0, 0)}
    assert '##CONFIRM=<ID=repeat,Description="The reason of repeat.">\n' in result.header


GOOD = files.callset([small("chr1", 1000)])


@pytest.mark.parametrize("given, reason", [
    ({"files": {"phased.vcf.gz": GOOD[:-28]}}, "phased.vcf.gz is incomplete: it has no end marker"),
    ({"files": {"mosaic.vcf.gz": files.callset([], "S2", files.MOSAIC)}}, "mosaic.vcf.gz is not of this sample alone"),
    ({"files": {"karyotype.json": karyotype() | {"schema_version": 2}}}, "karyotype.json has a schema version that this Task does not know"),
    ({"files": {"calls.g.vcf.gz": gvcf()[:-28]}}, "calls.g.vcf.gz is incomplete: it has no end marker"),
    ({"mosaic": [mosaic("chr1", 100)], "files": {"phased.vcf.gz": files.callset([], contigs={"chr2": 50_000})}}, "A callset has a contig that the phased callset does not name"),
    ({"modules": [Module("severus", (locus("inversions"), [ModuleResult.finding("inversion", "It is there.", [], [ModuleResult.variant("chr1", 1, "N", "<INV>", type="INV", end=100, records=["gone"])])]))]},
     "A module names a record that the callset does not have"),
], ids=["an incomplete callset", "a callset of another sample", "a newer karyotype", "an incomplete gVCF file", "an unknown contig", "a finding about a record that is gone"])
def test_a_file_that_cannot_be_right_stops_the_job(integrate, given, reason):
    run = integrate(wait=False, S1=given)
    with pytest.raises(AssertionError, match=reason):
        run.wait(timeout=60)
    assert not (run.results / "S1").exists()


def test_nobody_else_can_read_a_finding(integrate):
    """Another user can read a job log and see a command. Every other file is closed, also if a job fails."""
    severus = Module("severus", (locus("inversions"), [FOUND("inversion", "SECRETFINDING", [], [ModuleResult.variant("chr1", 77_777, "N", "<INV>", type="INV", end=88_888)])]))
    secret = {"records": [small("chr1", 31_313, name="SECRETRECORD")], "karyotype": karyotype("not_confident", name="47,SECRET"), "modules": [severus]}
    run, _ = integrate(PSEUDONYM=secret)
    broken = integrate(wait=False, PSEUDONYM=secret | {"files": {"blocks.bed": "chr1\tSECRETRECORD\t31313\n"}})
    with pytest.raises(AssertionError, match="The messages are in integrate.log in the work directory of this job"):
        broken.wait(timeout=60)
    assert "SECRETRECORD" in messages(broken), "The operator can still find the cause"
    for tried in (run, broken):
        logs = [path.read_text() for path in (tried.path / ".gwf/logs").rglob("*") if path.is_file()]
        assert logs and not [text for text in logs if re.search("SECRET|31.?313|77.?777", text)]
        open_files = [path for name in ("work", "results") for path in (tried.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
        assert not [path for path in open_files if re.search(b"SECRET|31313|77777", path.read_bytes() if path.suffix != ".gz" else gzip.decompress(path.read_bytes()))]
