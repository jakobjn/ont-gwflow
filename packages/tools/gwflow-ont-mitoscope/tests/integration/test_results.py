"""What the module says about invented reads of the public mitochondrial reference sequence, with the real tools."""

import gzip
import json
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems
from in_image import in_image
from synthetic_mitochondria import molecule, nuclear_copy, reads

GENOME = Path(__file__).resolve().parents[5] / "fixtures/reference/files/fasta.c981ddd9/tiny.fa"
SEQUENCES = {name: "".join(lines) for name, *lines in (record.splitlines() for record in GENOME.read_text().split(">")[1:])}
MITO = SEQUENCES["chrM"]
PARAMETERS = {"min_kmers": 2500, "max_unaligned": 200, "max_methylated": 0.5, "min_mapping_quality": 20, "min_base_quality": 20, "max_indel_quality": 30,
              "min_deletion_length": 25, "min_indel_share": 0.1, "min_snv_share": 0.0005, "sure_snv_share": 0.0025, "homopolymer_length": 5,
              "min_depth": 3, "min_reported_share": 0.05}
MAP = """minimap2 -ax map-ont -Y -y -t 2 genome.fa {name}.fq 2> /dev/null | samtools sort --write-index -o {name}.bam##idx##{name}.bam.bai
"""


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    """Run the Task for samples of FASTQ records, which are aligned to the genome first. Return the run directory and each document."""
    def judge(genome=GENOME, wait=True, **samples):
        image = runtime_image("gwflow-ont-mitoscope")
        (tmp_path / "genome.fa").write_bytes(genome.read_bytes())
        (tmp_path / "MT.fasta").write_text(f">MT\n{MITO}\n")
        for name, records in samples.items():
            (tmp_path / f"{name}.fq").write_text("".join(records))
        in_image(image, tmp_path, "samtools faidx genome.fa; kmc -k29 -ci1 -fm -t2 -m2 MT.fasta MT . > kmc.log 2>&1\n" + "".join(MAP.format(name=name) for name in samples))
        files = {"samples.json": {"samples": [*samples], "parameters": PARAMETERS}}
        files |= {path.name: path for path in tmp_path.iterdir() if path.suffix in (".fa", ".fai", ".fasta", ".kmc_pre", ".kmc_suf", ".bam", ".bai")}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": image})
        run.run()
        if not wait:
            return run
        run.wait()
        found = {name: json.loads((run.results / name / "result.json").read_text()) for name in samples}
        for document in found.values():
            assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, found
    return judge


def locus(document, name):
    return next(locus for locus in document["loci"] if locus["name"] == name)


def measured(document):
    return {row["metric"]: row["value"] for row in document["measurements"]}


def small(document):
    return {(finding["details"]["position"], finding["details"]["ref"], finding["details"]["alt"]): finding["details"]["share"]
            for finding in locus(document, "small_variants")["findings"]}


def test_changes_and_deletions_are_found_and_copies_in_the_nucleus_are_not(judge):
    everywhere = [(73, "G"), (16519, "C")]
    nuclear = nuclear_copy(MITO, 2000, 10000, [(8993, "G")])
    run, found = judge(
        changed=[*reads("whole", molecule(MITO, everywhere), 260), *reads("some", molecule(MITO, [*everywhere, (3243, "G")]), 120),
                 *reads("few", molecule(MITO, [*everywhere, (11778, "A")]), 14), *reads("deleted", molecule(MITO, everywhere, (8470, 13446)), 120, length=(6000, 11000)),
                 *reads("joined", nuclear, 30, length=(9000, 13000), circular=False),
                 *reads("inside", nuclear[3100:10900], 30, length=(5000, 7500), circular=False, methylated=True)],
        same=reads("whole", MITO, 60))
    variants = small(found["changed"])
    # The nuclear copies have 8993T>G, and 11778G>A is in too few molecules to report.
    assert variants.keys() == {(73, "A", "G"), (16519, "T", "C"), (3243, "A", "G")}, variants
    assert variants[73, "A", "G"] > 0.98 and variants[16519, "T", "C"] > 0.98 and 0.12 < variants[3243, "A", "G"] < 0.35, variants
    heteroplasmic = next(finding for finding in locus(found["changed"], "small_variants")["findings"] if finding["details"]["position"] == 3243)
    assert heteroplasmic["kind"] == "mitochondrial_variant" and heteroplasmic["regions"] == [{"chromosome": "chrM", "start": 3242, "end": 3243}]
    assert heteroplasmic["summary"].startswith("m.3243A>G is in about ") and heteroplasmic["details"]["reads"] > 20
    deletion, = locus(found["changed"], "large_deletions")["findings"]
    assert deletion["kind"] == "mitochondrial_deletion" and deletion["regions"] == [{"chromosome": "chrM", "start": 8469, "end": 13446}]
    assert deletion["details"]["length"] == 4977 and 0.1 < deletion["details"]["share"] < 0.35
    # What the integration adds to the callset
    variant, = heteroplasmic["variants"]
    assert [variant[name] for name in ("chromosome", "position", "reference", "alternative", "type", "share")] == ["chrM", 3243, "A", "G", None, heteroplasmic["details"]["share"]]
    variant, = deletion["variants"]
    assert [variant[name] for name in ("position", "reference", "alternative", "type", "end", "share")] == [8469, "N", "<DEL>", "DEL", 13446, deletion["details"]["share"]]
    values = measured(found["changed"])
    assert values["reads_like_nuclear_copies"] == 60 and values["reads_used"] == 514 and values["variants_below_the_reported_share"] >= 1, values
    assert [locus["state"] for locus in found["same"]["loci"]] == ["no_finding", "no_finding", "not_assessed"], found["same"]
    values = measured(found["same"])
    assert 20 < values["median_depth"] < 60 and values["lowest_visible_share"] == round(3 / values["lowest_depth"], 3)
    # The callset has all that the module looked at, on the contig of the genome.
    lines = gzip.decompress((run.results / "changed/calls.vcf.gz").read_bytes()).decode().splitlines()
    header, *records = [line.split("\t") for line in lines if not line.startswith("##")]
    assert header[-1] == "changed" and {("chrM", "73"), ("chrM", "3243"), ("chrM", "8470"), ("chrM", "11778"), ("chrM", "16519")} <= {(name, position) for name, position, *_ in records}


def test_the_ends_of_the_circular_genome(judge):
    """A change close to an end is found. Closer to it, or a deletion over it, nobody looks, and the document says so."""
    _, found = judge(ends=reads("whole", molecule(MITO, [(3, "G"), (10, "G"), (16560, "G"), (16567, "G")]), 60),
                     over=[*reads("whole", MITO, 50), *reads("deleted", molecule(MITO, deletion=(15000, 1500)), 50, length=(6000, 13000))])
    assert {position for position, *_ in small(found["ends"])} == {10, 16560}
    for document in found.values():
        origin = locus(document, "origin")
        assert origin["not_assessed"]["cause"] == "always" and origin["regions"] == [{"chromosome": "chrM", "start": 0, "end": 9}, {"chromosome": "chrM", "start": 16560, "end": 16569}]
    assert locus(found["over"], "large_deletions")["state"] == "no_finding"


def test_without_enough_reads_nothing_looks_normal(judge):
    nuclear = nuclear_copy(MITO, 2000, 10000)
    _, found = judge(
        none=reads("other", SEQUENCES["chr20"][120_000:160_000], 20, circular=False),
        short=reads("whole", MITO, 200, length=(500, 2000)),
        nuclear=reads("joined", nuclear, 30, length=(9000, 13000), circular=False),
        hole=reads("part", MITO[4000:15000], 40, circular=False, length=(5000, 9000)))
    for name, words in {"none": "No read", "short": "None of the 200 reads", "nuclear": "None of the", "hole": "fewer than 3 reads"}.items():
        for judged in ("small_variants", "large_deletions"):
            state = locus(found[name], judged)
            assert state["not_assessed"]["cause"] == "gate_failed" and words in state["not_assessed"]["reason"], (name, state)
    assert measured(found["none"])["median_depth"] is None and measured(found["hole"])["lowest_depth"] == 0


def test_nothing_about_the_sample_is_in_a_file_that_everybody_can_read(judge):
    run, _ = judge(S1=reads("whole", molecule(MITO, [(3243, "G")]), 60))
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    logs = [path.read_text(errors="replace") for path in readable if path.is_relative_to(run.path / ".gwf/logs")]
    assert logs and not any("3243" in text or "eads" in text for text in logs), logs
    assert not [path for path in readable if path.name.endswith((".bam", ".vcf.gz", ".fastq", ".log", ".txt", ".png")) or path.name == "result.json"]


def test_a_reference_that_is_not_the_one_of_the_tool_stops_the_job(judge, tmp_path):
    """Positions would mean something else, as in the old reference of 16,571 bases."""
    genome = tmp_path / "other.fa"
    genome.write_text(f">chrM\n{MITO[:300]}AC{MITO[300:]}\n")
    run = judge(genome=genome, wait=False, S1=reads("whole", MITO, 5))
    with pytest.raises(AssertionError, match="chrM of the genome is not the sequence"):
        run.wait()
    assert not (run.results / "S1").exists()
