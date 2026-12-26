"""What becomes of each kind of evidence in the integrated callset, and what a reader is told about places without an answer."""

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import evidence_files as files
import pytest
from evidence_files import NEVER, Module, cnvs, depth_record, gvcf, karyotype, large, locus, mosaic, small
from gwflow_ont_integrated_callset import FINDINGS_SCHEMA, GENE_COLUMNS, INFO, REASONS, UNANSWERED_COLUMNS, WHY_CHECK, ZYGOSITIES
from gwflow_ont_module_result import ModuleResult
from gwflow_ont_samples import schema_problems

GENES = [("chr1", 10_000, 20_000, "GENE_A"), ("chr1", 40_000, 50_000, "GENE_B"), ("chr1", 81_000, 84_000, "GENE_C"), ("chrX", 5_000, 15_000, "GENE_P"), ("chrX", 20_000, 30_000, "GENE_X"),
         ("chrY", 20_000, 30_000, "GENE_Y"), ("chr21", 10_000, 20_000, "GENE_21"), ("chrM", 100, 1000, "MT-A")]
EXONS = {"GENE_A": [(10_000, 11_000), (10_500, 12_000), (19_000, 20_000)]}
PARAMETERS = {"min_genotype_quality": 20, "confirm": [{"name": "not_validated", "reason": "Nothing is validated yet."}]}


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
            modules = parts.get("modules", [never_assessed()])
            documents = {module.document.module: module for module in modules}
            request["samples"][sample] = [*documents]
            for module in modules:
                module.document.sample = sample
            given |= {f"{sample}/{name}": content for name, content in {
                "phased.vcf.gz": files.callset(parts.get("records", ()), sample), "mosaic.vcf.gz": files.callset(parts.get("mosaic", ()), sample, files.MOSAIC),
                "calls.g.vcf.gz": parts.get("gvcf", gvcf()), "cnvs.json": parts.get("cnvs", cnvs()), "karyotype.json": parts.get("karyotype", karyotype()),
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
    # The callers gave this long insertion no type.
    assert [result.records["v1_7000"][name] for name in ("SVTYPE", "SVLEN")] == ["INS", "79"]
    added = result.records["mitoscope_1"]
    assert added["place"] == ("chrM", 3243) and added["alleles"] == ("A", "G") and [added[name] for name in ("SHARE", "EXPECTED_COPIES", "ZYGOSITY", "GT", "why", "FINDINGS", "MODULES")] == [
        "0.21", "many", "mitochondrial", "./.", "module_only", "mitoscope/small_variants/1", "mitoscope/small_variants/same"]
    assert result.metrics["records"] == {"phased": 8, "mosaic": 2, "added": 1} and result.metrics["tiers"] == {"PASS": 5, "check": 4, "MOSAIC;check": 2}
    assert result.records["v1_2000"]["PS"] == "900" and result.records["v1_2000"]["GT"] == "0|1"
    assert json.loads((run.results / "S1/versions.json").read_text())["htslib"] == "1.25"
