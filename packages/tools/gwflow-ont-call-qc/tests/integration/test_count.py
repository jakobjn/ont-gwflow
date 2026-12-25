"""What is counted in small callsets. Every expected number was counted by hand in the records above it."""

import gzip
import json
from pathlib import Path

import pytest
from gwflow_ont_samples import QC_METRICS_SCHEMA, schema_problems

ENTRY = Path(__file__).with_name("samples.py")
# chrX starts with 100 bases that it shares with chrY.
PAR = "chrX\t0\t100\nchrY\t0\t100\n"
REGION = {"caller": "qdnaseq", "chromosome": "chr1", "start": 0, "end": 900_000, "expected_copies": 2, "reason": None}
# The reference has only three autosomes, so nothing is expected on the others.
INDEX = "".join(f"{contig}\t1000\t0\t60\t61\n" for contig in ("chr1", "chr2", "chr22", "chrX", "chrY", "chrM", "chr3_random"))
COUNTS = ["snvs", "small_insertions", "small_deletions", "longcalld_snvs", "longcalld_small_insertions", "longcalld_small_deletions",
          "mosaic_variants", "sv_deletions", "sv_insertions", "sv_duplications", "sv_inversions", "sv_breakends"]


def vcf(*records):
    """A compressed VCF file. A record has a contig, a position, the alleles, a genotype, and then a filter."""
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    for contig, position, reference, alternatives, genotype, passed in records:
        lines.append(f"{contig}\t{position}\t.\t{reference}\t{alternatives}\t30\t{passed}\t.\tGT:GQ\t{genotype}:30")
    return compressed(lines)


def snvs(contig, *genotypes, start=101):
    """One transition for each genotype, at positions that follow each other."""
    return [(contig, start + number, "A", "G", genotype, "PASS") for number, genotype in enumerate(genotypes)]


def compressed(lines):
    return gzip.compress("\n".join([*lines, ""]).encode(), mtime=0)


def karyotype(sex_chromosomes="XX", reason=None):
    return {"schema_version": 1, "karyotype": f"46,{sex_chromosomes}" if reason is None else "not_confident", "sex_chromosomes": sex_chromosomes,
            "reason": reason, "autosome_depth": 8, "chromosomes": []}


def cnvs(*places, regions=(REGION,), not_assessed=()):
    return {"schema_version": 1, "error_mode": "read_depth", "not_assessed": [*not_assessed], "regions": [*regions], "cnvs": [
        {"id": f"depth_{kind}_{contig}_0_9", "chromosome": contig, "start": 0, "end": 9, "type": kind, "callers": ["qdnaseq"], "calls": []}
        for contig, kind in places]}


# A sample without a single call
EMPTY = {"deepvariant.vcf.gz": vcf(), "deepvariant.g.vcf.gz": vcf(), "longcalld.vcf.gz": vcf(), "mosaic.vcf.gz": vcf(), "sv.vcf.gz": vcf(),
         "cnvs.json": cnvs(), "karyotype.json": karyotype()}


@pytest.fixture
def start(run_directory, runtime_image):
    """A run directory with samples. Each is given by the files in which it differs from the empty one."""
    def start(samples, without_par=()):
        files = {"samples.json": {key: key not in without_par for key in samples}, "par.bed": PAR, "genome.fa.fai": INDEX}
        for key, changed in samples.items():
            files |= {f"{key}/{name}": content for name, content in (EMPTY | changed).items()}
        run = run_directory(ENTRY, files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-call-qc")}, cores=4)
        run.run()
        return run
    return start


@pytest.fixture
def count(start):
    """The value and the reason of every metric, by sample."""
    def count(samples, **options):
        run = start(samples, **options)
        run.wait()
        found = {}
        for key in samples:
            document = json.loads((run.results / key / "metrics.json").read_text())
            assert schema_problems(document, QC_METRICS_SCHEMA) == []
            found[key] = {metric["metric"]: (metric["value"], metric["reason"]) for metric in document["metrics"]}
        return found
    return count


def values(metrics, *names):
    assert all(metrics[name][1] is None for name in names), metrics
    return [metrics[name][0] for name in names]


def test_small_variants_are_counted_by_the_alleles_that_the_sample_carries(count):
    records = [
        ("chr1", 100, "A", "G", "0/1", "PASS"),  # Transition, heterozygous
        ("chr1", 200, "A", "C", "1/1", "PASS"),  # Transversion, homozygous
        ("chr1", 300, "C", "T,G", "1/2", "PASS"),  # One of each, heterozygous
        ("chr1", 400, "G", "A", "./1", "PASS"),  # Transition. The other half of the genotype is missing, so it is no part of het to hom.
        ("chr2", 500, "AT", "A,*", "1/2", "PASS"),  # Deletion. The * only repeats a deletion that has a record of its own.
        ("chr2", 600, "A", "ATT", "0|1", "PASS"),  # Insertion
        ("chr2", 700, "AT", "A,AG", "1/2", "PASS"),  # Deletion, and a transversion. The other allele is no SNV, so it is no part of het to hom.
        ("chr22", 100, "C", "T,G", "0/1", "PASS"),  # Transition, heterozygous. Nobody carries the G.
        ("chr22", 200, "A", "G", "1", "PASS"),  # Transition. One allele is no diploid genotype.
        ("chr22", 300, "A", "G", "0/1", "LowQual"), ("chr22", 400, "A", "G", "0/0", "RefCall"), ("chr22", 500, "A", "G", "./.", "NoCall"),
        ("chrX", 500, "A", "G", "0/1", "PASS"), ("chrM", 9, "A", "G", "0/1", "PASS"), ("chr1_random", 9, "A", "G", "0/1", "PASS"),
    ]
    mosaic = [("chr1", 100, "A", "G", "0/1", "MOSAIC"), ("chr1", 200, "A", "AT", "0/1", "MOSAIC"), ("chrX", 200, "A", "AT", "0/1", "MOSAIC")]
    found = count({"deepvariant": {"deepvariant.vcf.gz": vcf(*records)}, "longcalld": {"longcalld.vcf.gz": vcf(*records), "mosaic.vcf.gz": vcf(*mosaic)}})
    # Five transitions and three transversions. Three heterozygous sites, and one homozygous.
    assert values(found["deepvariant"], "snvs", "small_insertions", "small_deletions", "ti_tv_ratio", "het_hom_ratio") == [8, 1, 2, 1.6667, 3.0]
    assert values(found["deepvariant"], "longcalld_snvs", "mosaic_variants") == [0, 0]
    assert values(found["longcalld"], "longcalld_snvs", "longcalld_small_insertions", "longcalld_small_deletions", "mosaic_variants") == [8, 1, 2, 2]
    assert found["longcalld"]["snvs"] == (0, None)


def test_a_ratio_without_enough_variants_or_without_a_denominator_is_not_measured(count):
    def ratios(*records):
        return {"deepvariant.vcf.gz": vcf(*records)}

    found = count({
        "empty": {},
        "three": ratios(*snvs("chr1", "0/1", "0/1", "1/1")),
        "transitions": ratios(*snvs("chr1", "0/1", "0/1", "1/1", "1/1")),
        "heterozygous": ratios(*snvs("chr1", "0/1", "0/1", "0/1"), ("chr2", 9, "A", "T", "0/1", "PASS")),
        "homozygous": ratios(*snvs("chr1", "1/1", "1/1", "1/1"), ("chr2", 9, "A", "T", "1/1", "PASS")),
    })
    assert values(found["empty"], *COUNTS) == [0] * 12
    few = "There are {} SNVs on chr1 to chr22, and a ratio needs 4."
    assert found["empty"]["ti_tv_ratio"] == found["empty"]["het_hom_ratio"] == (None, few.format(0))
    assert found["three"]["ti_tv_ratio"] == found["three"]["het_hom_ratio"] == (None, few.format(3))
    assert found["transitions"]["ti_tv_ratio"] == (None, "There is no transversion to compare with.")
    assert found["transitions"]["het_hom_ratio"] == (1.0, None)
    assert found["heterozygous"]["het_hom_ratio"] == (None, "There is no homozygous SNV to compare with.")
    assert found["homozygous"]["het_hom_ratio"] == (0.0, None)  # A real value: the parents of this person can be related.


def test_an_autosome_of_the_reference_without_any_snv_is_counted(count):
    """The callset cannot name a chromosome that it lost, so the names come from the index of the reference."""
    whole = [*snvs("chr1", "0/1"), *snvs("chr2", "0/1"), *snvs("chr22", "1/1")]  # A child of related parents can have only homozygous SNVs somewhere.
    no_snv = [
        ("chr2", 100, "A", "AT", "0/1", "PASS"), ("chr2", 200, "A", "G", "0/1", "LowQual"), ("chr2", 300, "A", "G", "0/0", "RefCall"),
        ("chr2", 400, "AT", "A,*", "1/2", "PASS"), ("chr2", 500, "A", "G", "0/0", "PASS")]
    cases = {"whole": whole, "lost": whole[:2], "no_snv": [whole[0], *no_snv, whole[2]], "chrx": snvs("chrX", "0/1"), "no_records": []}
    found = count({f"{caller}_{case}": {f"{caller}.vcf.gz": vcf(*records)} for case, records in cases.items() for caller in ("deepvariant", "longcalld")})
    expected = {"whole": 0, "lost": 1, "no_snv": 1, "chrx": 3, "no_records": 3}
    for case, number in expected.items():
        # The other caller has no record at all in these samples.
        assert values(found[f"deepvariant_{case}"], "autosomes_without_snvs", "longcalld_autosomes_without_snvs") == [number, 3], case
        assert values(found[f"longcalld_{case}"], "autosomes_without_snvs", "longcalld_autosomes_without_snvs") == [3, number], case


def test_the_callable_fraction_counts_each_base_once(count):
    def block(contig, start, end, genotype, quality):
        return f"{contig}\t{start}\t.\tA\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP:PL\t{genotype}:{quality}:9:0,9,99"

    gvcf = compressed([
        "##fileformat=VCFv4.2",
        block("chr1", 1, 100, "0/0", 30),  # 100 callable bases
        block("chr1", 101, 150, "0/0", 19),  # 50 that are not
        "chr1\t151\t.\tACG\tA,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:MID:PL\t0/1:20:9:4,5,0:0.5,0:x:9,0,9",  # 3 callable bases
        block("chr1", 152, 160, "0/0", 5),  # 7 that are not, and 2 that the deletion covers already
        "chr1\t161\t.\tA\tG,<*>\t0\tNoCall\t.\tGT:GQ:DP:AD:VAF:MID:PL\t./.:40:9:6,3,0:0.3,0:x:0,9,9",  # 1 without a genotype
        block("chr1", 200, 219, "0/0", 50),  # 20 callable bases, after a gap in the reference
        block("chr2", 1, 19, "0/0", 1),  # 19 without reads
        block("chrX", 1, 900, "0/0", 50),
    ])
    found = count({"S1": {"deepvariant.g.vcf.gz": gvcf}, "empty": {}})
    assert values(found["S1"], "callable_fraction") == [0.615]  # 123 of 200
    assert found["empty"]["callable_fraction"] == (None, "The gVCF file of DeepVariant covers no base of chr1 to chr22.")


def test_heterozygosity_of_chrx_is_compared_with_the_autosomes_and_then_with_the_karyotype(count):
    """longcallD calls chrX as diploid whatever the karyotype is, so the comparison is not a circle."""
    autosomes = snvs("chr1", *["0/1"] * 6, *["1/1"] * 2)
    # Position 100 is the last one that chrX shares with chrY. It would change the result.
    one_copy = {"longcalld.vcf.gz": vcf(*autosomes, *snvs("chrX", "0/1", start=100), *snvs("chrX", *["1/1"] * 4))}
    two_copies = {"longcalld.vcf.gz": vcf(*autosomes, *snvs("chrX", *["0|1"] * 3, *["1|1"] * 3))}

    def sample(calls, *arguments):
        return calls | {"karyotype.json": karyotype(*arguments)}

    unclear = "chrX has 1.5 copies."
    found = count({
        "xy": sample(one_copy, "XY"), "xx": sample(two_copies, "XX"), "xxy": sample(two_copies, "XXY"), "x": sample(two_copies, "X"),
        "wrong": sample(one_copy, "XX"), "unclear": sample(two_copies, "not_confident", unclear),
        "few": {"longcalld.vcf.gz": vcf(*autosomes, *snvs("chrX", *["1/1"] * 3))},
        "homozygous": {"longcalld.vcf.gz": vcf(*snvs("chr1", *["1/1"] * 4), *snvs("chrX", *["1/1"] * 4))},
        "without_par": two_copies,
    }, without_par=["without_par"])

    def both(key):
        return [found[key][name] for name in ("chrx_relative_heterozygosity", "chrx_difference_from_karyotype")]

    # On the autosomes, 6 of 8 sites are heterozygous. On chrX, it is none of 4, or 3 of 6.
    assert both("xy") == [(0.0, None), (0.0, None)]
    assert both("wrong") == [(0.0, None), (1.0, None)]
    assert both("xx") == both("xxy") == [(0.6667, None), (0.3333, None)]
    assert both("x") == [(0.6667, None), (0.6667, None)]
    # Without a karyotype, the value itself stays visible.
    assert both("unclear") == [(0.6667, None), (None, f"The number of copies of chrX is not known: {unclear}")]
    assert both("few") == [(None, "longcallD has 3 SNVs with a full genotype on chrX, and a share needs 4.")] * 2
    assert both("homozygous") == [(None, "longcallD has no heterozygous SNV on chr1 to chr22 to compare with.")] * 2
    assert both("without_par") == [(None, "There is no file with the pseudoautosomal regions of chrX.")] * 2


def test_long_variants_are_counted_by_type(count):
    def structural(*records):
        return compressed(["##fileformat=VCFv4.2", *(f"{contig}\t9\t.\tA\t<{kind}>\t.\tPASS\tEND=99;SVTYPE={kind};SVLEN=9\tGT\t./."
                                                       for contig, kind in records)])

    found = count({
        "S1": {"sv.vcf.gz": structural(("chr1", "DEL"), ("chr2", "DEL"), ("chr2", "INS"), ("chr3", "DUP"), ("chr3", "INV"), ("chr4", "BND"), ("chrX", "DEL")),
               "cnvs.json": cnvs(("chr1", "DEL"), ("chr2", "DUP"), ("chr3", "DUP"), ("chrX", "DEL"))},
        "none": {"cnvs.json": cnvs(regions=[REGION | {"chromosome": "chrX"}], not_assessed=[
            {"caller": "spectre", "reason": "Spectre is switched off."}, {"caller": "qdnaseq", "reason": "The bundle has no bins."}])},
        "unusable": {"cnvs.json": cnvs(regions=[REGION | {"reason": "Too few reads."}])},
    })
    assert values(found["S1"], *COUNTS[-5:], "cnv_deletions", "cnv_duplications") == [2, 1, 1, 1, 1, 1, 2]
    for name in ("cnv_deletions", "cnv_duplications"):
        assert found["none"][name] == (None, "No caller judged the read depth of chr1 to chr22. Spectre is switched off. The bundle has no bins.")
        assert found["unusable"][name] == (None, "No caller judged the read depth of chr1 to chr22. Too few reads.")


def test_a_damaged_callset_fails_and_other_users_learn_nothing(start):
    whole = vcf(*snvs("chr1", *["0/1"] * 900))
    unknown = compressed(["##fileformat=VCFv4.2", "chr1\t9\t.\tA\t<CPX>\t.\tPASS\tSVTYPE=CPX\tGT\t0/1"])
    run = start({"good": {}, "cut": {"deepvariant.vcf.gz": whole[:-60]}, "unknown": {"sv.vcf.gz": unknown}})
    run.wait("count__good")
    for key in ("cut", "unknown"):
        with pytest.raises(AssertionError, match="Its messages can describe the sample, so they are in count.log"):
            run.wait(f"count__{key}")
        assert not (run.results / key).exists()
    written = [path for path in run.path.rglob("*") if path.name in ("metrics.json", "versions.json", "count.log") and path.is_file()]
    assert len(written) > 3 and not [path for path in written if path.stat().st_mode & 0o004]
