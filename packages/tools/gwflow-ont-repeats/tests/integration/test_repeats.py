"""What a reader learns about a repeat, with the real LongTR and STRdust on invented reads."""

import csv
import json
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import KARYOTYPE_SCHEMA, schema_problems
from synthetic_repeats import VERSION, Repeat, write_files

PARAMETERS = {"min_reads": 3, "min_mapping_quality": 10, "min_base_quality": 0}


def karyotype(sexes="XY", copies={}, name=None):
    return {"schema_version": 1, "karyotype": name or f"46,{sexes}", "sex_chromosomes": sexes, "reason": None if "not_confident" not in (name, sexes) else "It is not clear.",
            "autosome_depth": 20, "chromosomes": [
                {"chromosome": contig, "depth": 20, "bins": 20, "copies": number, "low_copies": number - 0.2, "high_copies": number + 0.2, "whole_copies": round(number)} for contig, number in copies.items()]}


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    """Run the Task on the repeats of one person. Return the run directory, and the loci of the document by name."""
    def judge(repeats, sexes=None, change=None, loci=None, wait=True, **options):
        chromosomes = karyotype(**({"sexes": sexes} if sexes else {}), **options)
        assert schema_problems(chromosomes, KARYOTYPE_SCHEMA) == []
        written = write_files(runtime_image("gwflow-ont-minimap2"), tmp_path, repeats)
        if change:
            change(tmp_path)
        files = {f"S1/{name}": path for name, path in written.items()} | {"S1/karyotype.json": chromosomes}
        files["samples.json"] = {"samples": {"S1": loci or [*repeats]}, "version": VERSION, "parameters": PARAMETERS}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-repeats")}, cores=2)
        run.run()
        if not wait:
            return run, None
        run.wait()
        document = json.loads((run.results / "S1/result.json").read_text())
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, {locus["name"]: locus for locus in document["loci"]}
    return judge


def alleles(run):
    with (run.results / "S1/alleles.tsv").open() as file:
        return [*csv.DictReader(file, delimiter="\t")]


def test_a_repeat_is_compared_with_the_ranges_of_the_catalogue(judge):
    run, loci = judge({"ONE_NORMAL": Repeat("chr1", ("CAG" * 17, "CAG" * 24)), "TWO_LONG": Repeat("chr2", ("CAG" * 17, "CAG" * 60))})
    assert loci["ONE_NORMAL"]["state"] == "no_finding" and loci["ONE_NORMAL"]["genes"] == ["NORMAL"]
    finding, = loci["TWO_LONG"]["findings"]
    assert finding["kind"] == "repeat_length"
    assert "17 (benign range) and 60 (pathogenic range)" in finding["summary"] and VERSION in finding["summary"], finding["summary"]
    assert finding["details"]["catalogue"]["version"] == VERSION


def test_a_copy_longer_than_the_reads_is_never_without_a_finding(judge):
    long = "CAG" * 2500
    _, loci = judge({
        "PHASED_A": Repeat("chr1", ("CAG" * 17, long)),
        "UNPHASED_B": Repeat("chr2", ("CAG" * 17, long), tagged=False),
        "BOTH_C": Repeat("chr3", (long, long)),
        "FEW_D": Repeat("chr4", ("CAG" * 17, long), reads=(10, 2)),
        "FEW_E": Repeat("chr5", ("CAG" * 17, long), reads=(10, 2), tagged=False),
        "UNSEEN_F": Repeat("chr6", ("CAG" * 17, long), reads=(10, 0)),
        "ONE_G": Repeat("chrX", (long,)),
    })
    for name in ("PHASED_A", "UNPHASED_B", "BOTH_C", "ONE_G"):
        finding, = loci[name]["findings"]
        assert finding["kind"] == "longer_than_reads" and finding["details"]["longer_than"] > 1000, name
        assert "longer than the reads" in finding["summary"]
    # LongTR leaves the cut reads out without a word, and sees two equal copies.
    details = loci["PHASED_A"]["findings"][0]["details"]
    assert [allele["ranges"] for allele in details["alleles"]["LongTR"]] == [["benign"], ["benign"]] and not details["tools_agree"]
    assert "The two tools disagree" in loci["PHASED_A"]["findings"][0]["summary"]
    # Both tools report two equal copies here, and neither says that reads are missing.
    reasons = {name: loci[name]["not_assessed"]["reason"] for name in ("FEW_D", "FEW_E", "UNSEEN_F")}
    assert "2 reads end in the repeat" in reasons["FEW_D"] and "2 reads end in the repeat" in reasons["FEW_E"]
    assert "0 reads of one of the two haplotypes" in reasons["UNSEEN_F"]


def test_a_repeat_that_a_tool_leaves_out_is_not_assessed(judge):
    normal = "CAG" * 17, "CAG" * 22
    _, loci = judge({
        "NONE_A": Repeat("chr1", normal, reads=(0, 0)),
        "FEW_B": Repeat("chr2", normal, reads=(1, 1)),
        "THREE_C": Repeat("chr21", normal),
        "UNCLEAR_D": Repeat("chrX", normal),
        "THREE_LONG_E": Repeat("chr18", ("CAG" * 17, "CAG" * 60)),
        "NOTHING_F": Repeat("chr3", normal, ranges=(None, None, None)),
        "GOOD_G": Repeat("chr4", normal),
    }, sexes="not_confident", name="not_confident", copies={"chr1": 2, "chr2": 2, "chr3": 2, "chr4": 2, "chr18": 3, "chr21": 3})
    reasons = {name: loci[name]["not_assessed"] for name in ("NONE_A", "FEW_B", "THREE_C", "UNCLEAR_D", "NOTHING_F")}
    assert {name: reason["cause"] for name, reason in reasons.items()} == {name: "gate_failed" for name in reasons} | {"NOTHING_F": "always"}
    for name in ("NONE_A", "FEW_B"):
        # LongTR has no record of such a repeat in its callset. Only its log has the reason.
        assert "STRdust has no result for each copy" in reasons[name]["reason"] and "LongTR left it out" in reasons[name]["reason"]
        assert "too few reads" in reasons[name]["reason"]
    assert "3 copies of chr21" in reasons["THREE_C"]["reason"] and "chrX is not clear" in reasons["UNCLEAR_D"]["reason"]
    # A long copy is told in any case, together with the doubt.
    assert "3 copies of chr18" in loci["THREE_LONG_E"]["findings"][0]["summary"]
    assert loci["GOOD_G"]["state"] == "no_finding"


def test_each_copy_needs_the_reads_that_strdust_asks_for(judge):
    """With too few reads of a haplotype, STRdust puts all reads together, and then two equal copies can be one copy."""
    _, loci = judge({
        "TWO_A": Repeat("chr1", ("CAG" * 17, "CAG" * 60), reads=(10, 2)),
        "TWO_B": Repeat("chr2", ("CAG" * 17, "CAG" * 22), reads=(10, 2)),
        "JOINED_C": Repeat("chr3", ("CAG" * 17, "CAG" * 22), joined=2),
        "JOINED_D": Repeat("chr4", ("CAG" * 17, "CAG" * 22), joined=2, tagged=False),
        "JOINED_E": Repeat("chrX", ("CAG" * 17,), joined=2, tagged=False),
    })
    assert loci["TWO_A"]["state"] != "no_finding"
    assert "2 reads of one of the two haplotypes cross the repeat" in loci["TWO_B"]["not_assessed"]["reason"]
    # Enough reads of each copy cross the repeat, so a read that ends there says nothing about another copy.
    assert loci["JOINED_C"]["state"] == loci["JOINED_E"]["state"] == "no_finding"
    assert "2 reads end in the repeat" in loci["JOINED_D"]["not_assessed"]["reason"]


def test_the_only_chrx_of_a_man_has_one_length(judge):
    run, loci = judge({"MAN_A": Repeat("chrX", ("CGG" * 30,), motif="CGG", ranges=((5, 44), (45, 200), (201, 2000)), tagged=False)})
    assert loci["MAN_A"]["state"] == "no_finding"
    assert [(row["tool"], row["copy"], row["units"]) for row in alleles(run)] == [("STRdust", "1", "30"), ("LongTR", "1", "30")]


def test_ranges_are_told_as_the_catalogue_has_them(judge):
    _, loci = judge({
        "OVERLAP_A": Repeat("chr1", ("ATTCT" * 14, "ATTCT" * 20), motif="ATTCT", units=14, ranges=((10, 15), (16, 25), (20, 4500))),
        "GAP_B": Repeat("chr2", ("CAG" * 17, "CAG" * 35), ranges=((9, 34), (36, 37), (38, 68))),
        "ABOVE_C": Repeat("chr3", ("CAG" * 17, "CAG" * 80), ranges=((9, 34), (36, 37), (38, 68))),
        "SHORTER_D": Repeat("chr4", ("TTTG" * 4, "TTTG" * 3), motif="TTTG", units=5, ranges=((4, 4), None, (3, 3))),
        "ONLY_E": Repeat("chr5", ("CAG" * 17, "CAG" * 22), ranges=(None, None, (80, 257))),
    })
    said = {name: locus["findings"][0]["summary"] for name, locus in loci.items()}
    assert "20 (intermediate and pathogenic ranges)" in said["OVERLAP_A"]
    assert "35 (in none of the ranges)" in said["GAP_B"]
    assert "80 (above the pathogenic range)" in said["ABOVE_C"]
    assert "3 (pathogenic range)" in said["SHORTER_D"]
    assert "17 (in none of the ranges)" in said["ONLY_E"] and "no benign range" in said["ONLY_E"]


def test_another_motif_counts_more_than_the_length(judge):
    options = {"motif": "AAAAG", "units": 11, "pathogenic": ("AAGGG", "ACAGG"), "ranges": ((0, 11), (11, 200), (400, 2750))}
    _, loci = judge({
        "USUAL_A": Repeat("chr1", ("AAAAG" * 11, "AAAAG" * 40), **options),
        "OTHER_B": Repeat("chr2", ("AAAAG" * 11, "AAGGG" * 60), **options),
    })
    assert loci["USUAL_A"]["state"] == "no_finding"
    finding, = loci["OTHER_B"]["findings"]
    assert finding["kind"] == "pathogenic_motif" and "60 of them AAGGG or ACAGG" in finding["summary"], finding["summary"]


def test_two_phase_sets_that_meet_at_the_repeat(judge):
    _, loci = judge({"MEET_A": Repeat("chr1", ("CAG" * 17, "CAG" * 60), boundary=True, reads=(16, 16)), "MEET_B": Repeat("chr2", ("CAG" * 17, "CAG" * 22), boundary=True, reads=(16, 16))})
    assert "17 (benign range) and 60 (pathogenic range)" in loci["MEET_A"]["findings"][0]["summary"]
    assert loci["MEET_B"]["state"] == "no_finding"


def open_to_others(run):
    """The files of a run directory that other users of the computer can read."""
    return [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
            if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]


def test_nothing_about_the_sample_is_in_a_file_that_everybody_can_read(judge):
    run, _ = judge({"LONG_A": Repeat("chr1", ("CAG" * 17, "CAG" * 60))})
    assert all(path.stat().st_mode & 0o007 == 0 for path in (run.results / "S1").iterdir())
    logs = [path.read_text(errors="replace") for path in open_to_others(run) if path.is_relative_to(run.path / ".gwf/logs")]
    assert logs and not any("LONG_A" in text or "pathogenic" in text for text in logs), logs
    assert not [path for path in open_to_others(run) if path.name.startswith(("result", "alleles", "strdust", "longtr", "repeats.log"))]


def test_a_damaged_alignment_stops_the_module_without_telling_a_finding(judge):
    def damage(directory):
        content = bytearray((directory / "alignment.bam").read_bytes())
        content[len(content) // 2:len(content) // 2 + 1000] = bytes(1000)
        (directory / "alignment.bam").write_bytes(content)

    run, _ = judge({"LONG_A": Repeat("chr1", ("CAG" * 17, "CAG" * 60))}, change=damage, wait=False)
    assert run.gwflow("wait", check=False).returncode and not (run.results / "S1/result.json").exists()
    logs = [path.read_text(errors="replace") for path in open_to_others(run) if path.is_relative_to(run.path / ".gwf/logs")]
    assert any("they are in repeats.log" in text for text in logs) and not any("LONG_A" in text for text in logs)
