"""Which haplotypes are found at each locus, and when the module says that it cannot judge one."""

import json
import re
from pathlib import Path

import pytest
import synthetic_graph as graph
import synthetic_panel as panel
from gwflow_ont_locityper import panel_loci
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import KARYOTYPE_SCHEMA, schema_problems
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
GENOME = panel.genome()
LOCI = "chr1\t6250\t11250\tINSERTION\nchr1\t15250\t18250\tDELETION\nchr2\t1250\t4250\tOTHER\n"
PARAMETERS = {"background_region": f"{panel.BACKGROUND}:1-{len(GENOME[panel.BACKGROUND])}"}
A1, A2, B1, C1, C2 = ("A", 1), ("A", 2), ("B", 1), ("C", 1), ("C", 2)
MAP = "minimap2 -ax lr:hq -t 2 genome.fa {name}.fq 2> /dev/null | samtools sort --no-PG -o {name}.bam -; samtools index {name}.bam\n"


def karyotype(name="46,XX", **copies):
    return {"schema_version": 1, "karyotype": name, "sex_chromosomes": "XX", "reason": "It is not clear." if name == "not_confident" else None, "autosome_depth": 16, "chromosomes": [
        {"chromosome": contig, "depth": 16, "bins": 30, "copies": copies.get(contig, 2), "low_copies": 1.8, "high_copies": 2.2, "whole_copies": None} for contig in GENOME if contig != "chrEBV"]}


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    """Run the Tasks for samples of (FASTQ records, karyotype). Return the run directory, and each document."""
    def judge(samples, loci=LOCI, wait=True):
        image = runtime_image("gwflow-ont-locityper")
        (tmp_path / "genome.fa").write_text(panel.fasta(GENOME))
        files = {"samples.json": {"samples": [*samples], "loci": "loci_of_the_module.bed", "parameters": PARAMETERS}, "loci.bed": LOCI, "loci_of_the_module.bed": loci,
                 "pangenome.vcf.gz": EXAMPLE / "pangenome.vcf.gz"}
        for name, (records, chromosomes) in samples.items():
            (tmp_path / f"{name}.fq").write_text(records)
            assert schema_problems(chromosomes, KARYOTYPE_SCHEMA) == []
            files[f"{name}.json"] = chromosomes
        in_image(image, tmp_path, "samtools faidx genome.fa\n" + "".join(MAP.format(name=name) for name in samples))
        files |= {path.name: path for path in tmp_path.glob("*") if path.suffix in (".fa", ".fai", ".bam", ".bai")}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": image}, cores=2)
        run.run()
        if not wait:
            return run
        run.wait()
        found = {name: json.loads((run.results / name / "result.json").read_text()) for name in samples}
        for document in found.values():
            assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
            assert [locus["name"] for locus in document["loci"]] == [locus.name for locus in panel_loci(run.path / "loci.bed")]
        return run, found
    return judge


def haplotypes(document):
    """What was found at each locus, or why nothing was."""
    return {locus["name"]: locus["not_assessed"]["reason"] if locus["not_assessed"] else [finding["details"]["haplotypes"] for finding in locus["findings"]] for locus in document["loci"]}


def test_the_haplotypes_of_a_person_are_found(judge):
    run, found = judge({name: (panel.reads(name, copies, GENOME, length=3000), karyotype()) for name, copies in {"S1": (A1, A2), "S2": (B1, C2), "S3": (C1, C1)}.items()})
    for name, expected in {"S1": ["A.1", "A.2"], "S2": ["B.1", "C.2"], "S3": ["C.1", "C.1"]}.items():
        assert haplotypes(found[name]) == dict.fromkeys(["INSERTION", "DELETION", "OTHER"], [expected]), name
        assert json.loads((run.results / name / "genotypes.json").read_text())["OTHER"]["genotype"].split(",") == expected
        assert "public genomes" in " ".join(found[name]["limitations"])
        assert json.loads((run.results / name / "versions.json").read_text()) == {"locityper": "1.8.2"}
    texts = {name: found[name]["loci"][0]["findings"][0]["summary"] for name in found}
    assert "A.1 and A.2" in texts["S1"] and "C.1 of the panel best, on both copies" in texts["S3"]
    details = found["S1"]["loci"][0]["findings"][0]["details"]
    assert details["probability"] > 0.99 and details["reads"] > 20 and details["reads_that_fit_other_haplotypes_better"] == 0

    # The haplotypes of these loci can identify a person.
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    logs = [path.read_text(errors="replace") for path in readable if path.is_relative_to(run.path / ".gwf/logs")]
    assert logs and not any(re.search(r"\b[ABC]\.[12]\b", text) for text in logs)
    assert not [path for path in readable if path.name in ("result.json", "genotypes.json", "locityper.log")]
    kept = [path for directory in (run.path / "work").glob("genotype*") for path in directory.rglob("*")]
    assert any(path.name == "locityper.log" for path in kept)
    assert not [path for path in kept if path.name in ("reads.fq", "aln.bam", "haplotypes.fa.gz")], "The unpacked database is still there"


def test_a_locus_that_cannot_be_judged_says_why(judge):
    """Locityper itself names two haplotypes even with one read, and ends without an error if it fails at a locus."""
    both = (A1, A2)
    everything = panel.reads("S1", both, GENOME, length=3000)
    without = panel.reads("S1", both, GENOME, length=3000, leave_out=["chr1"])
    one = panel.reads("one", both, GENOME, length=3000, depth=0.25, leave_out=[*(GENOME.keys() - {"chr1"})])
    _, found = judge({
        "none": (without, karyotype()), "one": (without + one, karyotype()), "long": (panel.reads("S1", both, GENOME, length=6000), karyotype()),
        "three": (everything, karyotype("47,XX,+2", chr2=3)), "unsure": (everything, karyotype("not_confident", chr1=2.4, chr2=None)),
        "nobody": (everything, karyotype("48,XX,+1,+2")),
    })
    found = {name: haplotypes(document) for name, document in found.items()}
    pair = [["A.1", "A.2"]]
    assert found["none"]["OTHER"] == found["long"]["INSERTION"] == found["three"]["INSERTION"] == found["unsure"]["DELETION"] == pair
    assert found["none"]["INSERTION"] == found["none"]["DELETION"] == "No read fits this locus."
    assert "Too few reads" in found["one"]["INSERTION"]
    assert "too short for the reads" in found["long"]["DELETION"] and "too short for the reads" in found["long"]["OTHER"]
    assert found["three"]["OTHER"] == "The sample does not have two copies of chr2 but 3, and Locityper is used here for two."
    assert found["unsure"]["OTHER"] == "The number of copies of chr2 is not clear in this sample, and Locityper needs two."
    assert not [locus for locus, reason in found["nobody"].items() if "two copies" not in reason]


def test_a_locus_without_a_result_for_no_known_reason_stops_the_job(judge):
    """It could be a program without enough memory. Nobody must take that for a sample without enough reads."""
    run = judge({"S1": (panel.reads("S1", (A1, A2), GENOME, length=3000), karyotype())}, loci=LOCI + "chr2\t6250\t9250\tELSEWHERE\n", wait=False)
    with pytest.raises(AssertionError, match="Locityper failed at these loci: ELSEWHERE"):
        run.wait()
    assert not (run.results / "S1").exists()
