"""Which stretches with two equal copies are reported, and when the module says that it cannot judge a chromosome."""

import gzip
import json
import random
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import CNV_CALLSET_SCHEMA, KARYOTYPE_SCHEMA, schema_problems

MB = 1_000_000
CONTIGS = {**{f"chr{number}": 30 * MB for number in range(1, 8)}, "chr21": 30 * MB, "chrX": 30 * MB, "chrY": 10 * MB, "chrM": 16569}
PARAMETERS = {"min_length": 5 * MB, "max_gap": MB, "min_snvs": 1000, "allele_frequency": 0.4, "genotype_error": 30, "imprinted_chromosomes": ["chr6"]}


def callset(same, only=(), missing=(), extra=(), sample="S1"):
    """A callset with an SNV every 10 kb. Two of three are on one copy, and none in the stretches of `same`: (chromosome, start, end)."""
    source = random.Random(5)
    lines = ["##fileformat=VCFv4.2", *(f"##contig=<ID={name},length={length}>" for name, length in CONTIGS.items()),
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample])]
    records = [(name, position, "A", "G", "PASS", "", "1/1" if any(place == name and start <= position < end for place, start, end in same) else source.choice(["0|1", "1|0", "1/1"]))
               for name, length in CONTIGS.items() for position in range(10_000, length, 10_000)
               if name not in ("chrM", "chrY", *only) and not any(place == name and start <= position < end for place, start, end in missing)]
    order = [*CONTIGS]
    for name, position, ref, alt, tier, info, genotype in sorted([*records, *extra], key=lambda record: (order.index(record[0]), record[1])):
        lines.append("\t".join([name, str(position), ".", ref, alt, ".", tier, info or ".", "GT", genotype]))
    return "\n".join([*lines, ""])


def karyotype(name="46,XX", sexes="XX", copies={}):
    return {"schema_version": 1, "karyotype": name, "sex_chromosomes": sexes, "reason": None if "not_confident" not in (name, sexes) else "It is not clear.",
            "autosome_depth": 30, "chromosomes": [
                {"chromosome": contig, "depth": 30, "bins": 30, "copies": copies.get(contig, 2), "low_copies": 1.8, "high_copies": 2.2} for contig in CONTIGS if contig not in ("chrM", "chrY")]}


def cnvs(*judged, deletions=()):
    regions = [{"caller": "qdnaseq", "chromosome": name, "start": 0, "end": CONTIGS[name], "expected_copies": 2, "reason": None} for name in judged]
    return {"schema_version": 1, "error_mode": "read_depth", "not_assessed": [{"caller": "spectre", "reason": "Off."}], "regions": regions, "cnvs": [
        {"id": f"depth_DEL_{name}", "chromosome": name, "start": start, "end": end, "type": "DEL", "callers": ["qdnaseq"],
         "calls": [{"caller": "qdnaseq", "start": start, "end": end, "copies": 1}]} for name, start, end in deletions]}


@pytest.fixture
def judge(run_directory, runtime_image):
    """Run the Task for samples of (callset, karyotype, CNV callset). Return the run directory and each document."""
    def judge(**samples):
        files = {"samples.json": {"samples": [*samples], "contigs": CONTIGS, "parameters": PARAMETERS}}
        for key, (calls, chromosomes, depth) in samples.items():
            assert schema_problems(chromosomes, KARYOTYPE_SCHEMA) == schema_problems(depth, CNV_CALLSET_SCHEMA) == []
            calls = calls.replace("\tFORMAT\tS1\n", f"\tFORMAT\t{key}\n")
            files |= {f"{key}/calls.vcf.gz": gzip.compress(calls.encode()), f"{key}/calls.vcf.gz.tbi": b"unused", f"{key}/karyotype.json": chromosomes, f"{key}/cnvs.json": depth}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-homozygosity")}, cores=2)
        run.run()
        run.wait()
        found = {key: json.loads((run.results / key / "result.json").read_text()) for key in samples}
        for document in found.values():
            assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, found
    return judge


def states(document):
    return {locus["name"]: locus["state"] for locus in document["loci"]}


def test_long_stretches_are_found_and_deletions_are_not_among_them(judge):
    same = [("chr1", 10 * MB, 18 * MB), ("chr2", 10 * MB, 14 * MB), ("chr3", 5 * MB, 20 * MB), ("chr4", 0, 30 * MB), ("chr5", 2 * MB, 28 * MB), ("chr6", 20 * MB, 30 * MB)]
    calls = callset(same, missing=[("chr4", 12 * MB, 16 * MB)])
    _, found = judge(S1=(calls, karyotype(), cnvs("chr1", "chr2", "chr3", "chr4", "chr5", deletions=[("chr3", 5 * MB, 20 * MB), ("chr5", 9 * MB, 12 * MB)])))
    document = found["S1"]
    # The stretch on chr2 is too short, and one of the two copies is missing on chr3.
    assert states(document) == {"chr1": "finding", "chr2": "no_finding", "chr3": "no_finding", "chr4": "finding", "chr5": "finding", "chr6": "finding",
                                "chr7": "no_finding", "chr21": "no_finding", "chrX": "no_finding"}
    stretches = {locus["name"]: [(region["start"], region["end"]) for finding in locus["findings"] for region in finding["regions"]] for locus in document["loci"]}

    def near(chromosome, *expected):
        assert len(stretches[chromosome]) == len(expected), stretches
        for (start, end), (first, last) in zip(stretches[chromosome], expected):
            assert abs(start - first * MB) < 100_000 and abs(end - last * MB) < 100_000, (chromosome, stretches[chromosome])

    near("chr1", (10, 18))
    # Nothing is known about a gap without variants, such as a centromere, so it is no part of a stretch.
    near("chr4", (0, 12), (16, 30))
    near("chr5", (2, 9), (12, 28))
    near("chr6", (20, 30))
    first, = document["loci"][0]["findings"]
    assert first["kind"] == "same_copies" and first["details"] == {"length": first["regions"][0]["end"] - first["regions"][0]["start"], "share_of_chromosome": 0.27,
                                                                  "checked_for_deletions": True, "imprinted_chromosome": False}
    assert first["summary"].startswith("Both copies of chr1 are the same from 10.0 to 18.0 Mb (8.0 Mb, 27% of the chromosome).")
    last, = document["loci"][5]["findings"]
    # No caller judged the depth of chr6, so a deletion could look the same.
    assert (last["details"]["checked_for_deletions"], last["details"]["imprinted_chromosome"]) == (False, True)
    assert "one copy could be missing" in last["summary"] and "depends on the parent" in last["summary"]
    assert {"metric": "stretches_shortened_by_deletions", "value": 2, "reason": None} in document["measurements"]


def test_a_chromosome_that_cannot_be_judged_never_looks_like_one_without_a_stretch(judge):
    whole = [(name, 0, 30 * MB) for name in ("chr1", "chr2", "chr21", "chrX")]
    unclear = karyotype("not_confident", "not_confident", copies={"chr2": 1.1, "chr3": None})
    _, found = judge(
        man=(callset(whole, missing=[("chr1", 5 * MB, 30 * MB)]), karyotype("47,XY,+21", "XY"), cnvs("chr1")),
        unclear=(callset(whole), unclear, cnvs("chr1")),
        empty=(callset([], only=CONTIGS), karyotype(), cnvs()))
    man = {locus["name"]: locus for locus in found["man"]["loci"]}
    reasons = {name: locus["not_assessed"]["reason"] for name, locus in man.items() if locus["not_assessed"]}
    assert reasons.keys() == {"chr1", "chr21", "chrX"}  # chr2 has a stretch over its whole length.
    assert "499" in reasons["chr1"] and "1000" in reasons["chr1"] and "3 copies" in reasons["chr21"] and "one copy" in reasons["chrX"], reasons
    assert states(found["unclear"]) == {"chr1": "finding", "chr2": "not_assessed", "chr3": "not_assessed", "chr4": "no_finding", "chr5": "no_finding", "chr6": "no_finding",
                                        "chr7": "no_finding", "chr21": "finding", "chrX": "not_assessed"}
    assert set(states(found["empty"]).values()) == {"not_assessed"}
    assert {locus["not_assessed"]["cause"] for document in found.values() for locus in document["loci"] if locus["not_assessed"]} == {"gate_failed"}


def test_only_variants_that_two_kinds_of_evidence_support_count(judge):
    """A single caller's wrong SNVs on one copy must not break a stretch, and neither do insertions."""
    extra = [("chr1", position + 1, "A", "G", "check", "", "0/1") for position in range(10 * MB, 18 * MB, 20_000)]
    extra += [("chr1", position + 2, "A", "AT", "PASS", "", "0/1") for position in range(10 * MB, 18 * MB, 20_000)]
    _, found = judge(S1=(callset([("chr1", 10 * MB, 18 * MB)], extra=extra), karyotype(), cnvs("chr1")))
    assert found["S1"]["loci"][0]["state"] == "finding"


def test_nothing_about_the_sample_is_in_a_file_that_everybody_can_read(judge):
    run, _ = judge(S1=(callset([(name, 0, 30 * MB) for name in CONTIGS]), karyotype(), cnvs()))
    assert (run.results / "S1/result.json").stat().st_mode & 0o007 == 0
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    logs = [path.read_text(errors="replace") for path in readable if path.is_relative_to(run.path / ".gwf/logs")]
    assert logs and not any("chr1" in text or "Both copies" in text or "stretch" in text for text in logs), logs
    assert not [path for path in readable if path.name.startswith(("roh", "sites", "result"))]


@pytest.mark.parametrize("content, reason", [
    (gzip.compress(callset([]).encode())[:-5000], "Its messages can hold findings"),
    (gzip.compress(callset([], sample="S2").encode()), "Its messages can hold findings"),
], ids=["incomplete", "of another sample"])
def test_a_callset_that_cannot_be_read_stops_the_job(run_directory, runtime_image, content, reason):
    files = {"samples.json": {"samples": ["S1"], "contigs": CONTIGS, "parameters": PARAMETERS}, "S1/calls.vcf.gz": content, "S1/calls.vcf.gz.tbi": b"unused",
             "S1/karyotype.json": karyotype(), "S1/cnvs.json": cnvs()}
    run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-homozygosity")})
    run.run()
    with pytest.raises(AssertionError, match=reason):
        run.wait()
    assert not (run.results / "S1").exists()
