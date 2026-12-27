"""A family from its reads to what the parents say about each variant, and to the report of the child."""

import csv
import gzip
import json
import shutil
from pathlib import Path

import evidence_files as files
import pytest
import review_files
from in_image import in_image
from invented_reads import CONTIGS, GENOME, PAR, REPEATS, Family
from karyotype_documents import karyotype
from review_documents import SIGNATURES, Page
from synthetic_sample import delivery

IMAGES = "minimap2", "sniffles2", "longphase", "integration", "inheritance", "candidate-ranking", "clinical-report"
PEOPLE = {"S1": "child", "S2": "mother", "S3": "father"}
NEVER = files.locus("GENE_C", ("chrY", 15_000, 16_000), decides=("small", "structural", "copy_number"), genes=("GENE_C",))


def merged(family, person):
    """The variants of a person as the merge of all callers writes them: without a phase. Each person has other names for them, as in real callsets."""
    records = []
    for name in family.sites:
        if record := family.record(person, name):
            contig, position, _, before, after, _, tier, info, _, values = record
            info = dict(item.split("=") for item in info.split(";"))
            known = {"CALLERS": "deepvariant,longcalld", "MERGE": "agree", "ERROR_MODES": "pileup,phased_consensus"} | {key: info[key] for key in ("SVTYPE", "SVLEN", "END") if key in info}
            genotype = {"0|1": "0/1", "1|0": "0/1"}.get(call := values.split(":")[0], call)
            records.append([contig, position, name if person == "child" else f"{person}_{name}", before, after, "50", tier, known, genotype])
    return records


def write_inputs(family, directory, images):
    (directory / "genome.fa").write_text("".join(f">{name}\n{bases}\n" for name, bases in GENOME.items()))
    for name, content in {"repeats.bed": REPEATS, "par.bed": PAR}.items():
        (directory / name).write_text(content)
    (directory / "genes.gff3.gz").write_bytes(files.annotation([("chr1", 5000, 15_000, "GENE_A"), ("chr2", 5000, 25_000, "GENE_B"), ("chrY", 15_000, 16_000, "GENE_C")]))
    (directory / "referral.json").write_text(json.dumps({"hpo_terms": [], "gene_panel": None}))
    in_image(images["minimap2"], directory, "samtools faidx genome.fa; minimap2 -x lr:hq -d genome.mmi genome.fa 2> /dev/null")
    for number, (sample, person) in enumerate(PEOPLE.items(), 1):
        folder = directory / sample
        folder.mkdir()
        bases = "".join(family.reads(person)).splitlines()[1::4]
        (folder / "reads.bam").write_bytes(delivery([(None, None, read) for read in bases], run=number, laboratory_id=f"LAB-{number}")[0])
        holes = [(contig, start, end, 3, 1) for who, contig, start, end in family.holes if who == person]
        files.Module("never_assessed", (NEVER, "always", "Another gene is almost the same."), sample=sample).text(folder / "never_assessed.json")
        for name, content in {"merged.vcf.gz": files.callset(merged(family, person), sample, contigs=CONTIGS), "mosaic.vcf.gz": files.callset([], sample, files.MOSAIC, CONTIGS),
                              "calls.g.vcf.gz": files.gvcf(holes, CONTIGS)}.items():
            (folder / name).write_bytes(content)
        for name, document in {"verdict.json": review_files.alignment_verdict(), "karyotype.json": karyotype(family.sexes[person]), "cnvs.json": files.cnvs(contigs=CONTIGS)}.items():
            (folder / name).write_text(json.dumps(document))
    # The header must be compressed by bgzip itself, or the index does not fit.
    in_image(images["inheritance"], directory, """for file in S?/merged.vcf.gz S?/mosaic.vcf.gz; do
    gzip -dc $file | bgzip > $file.new && mv $file.new $file && tabix --preset vcf $file
done""")


@pytest.fixture
def boy():
    family = Family("XY")
    for number in range(5):
        family.passed_on(f"of_mother_{number}", "chr1", 4100 + 2000 * number, "m1")
        family.passed_on(f"of_father_{number}", "chr1", 5100 + 2000 * number, "f1")
    family.passed_on("both_have_it", "chr1", 6300, "m1 f2")
    family.add("new", "chr1", 7300, "cf")
    # LongPhase gets only what passed, so this one has no phase. Its reads still have a haplotype.
    family.add("new_and_unsure", "chr1", 8500, "cm", tier="check")
    family.add("not_looked", "chr1", 9300, "cf")
    family.holes.append(("mother", "chr1", 9280, 9320))
    family.passed_on("deletion", "chr2", 10_001, "f1", GENOME["chr2"][10_000:10_300])
    family.add("insertion", "chr2", 20_001, "cm", "", GENOME["chrM"][5000:5200])
    family.passed_on("of_mother_on_X", "chrX", 20_100, "m1")
    family.add("new_on_X", "chrX", 25_300, "cm")
    return family


def test_from_the_reads_to_the_answers_of_the_parents(boy, run_directory, runtime_image, tmp_path):
    images = {name: str(runtime_image(f"gwflow-ont-{name}")) for name in IMAGES}
    write_inputs(boy, tmp_path, images)
    given = {str(path.relative_to(tmp_path)): path for path in tmp_path.rglob("*") if path.is_file()}
    run = run_directory(Path(__file__).with_name("families_from_reads.py"), files=given, env={"IMAGES": json.dumps(images)}, cores=3, memory="4g")
    run.run()
    run.wait(timeout=500)

    results = run.results / "S1/A3/family"
    lines = [line.split("\t") for line in gzip.open(results / "origins.vcf.gz", "rt").read().splitlines() if line[0] != "#"]
    says = {fields[2]: dict(item.partition("=")[::2] for item in fields[7].split(";")) for fields in lines}
    # The answers come from who has the variant on which copy, and no tool knows that.
    assert {name: (info["ORIGIN"], info["MOTHER"], info["FATHER"], info.get("COPY"), info.get("COPY_BY")) for name, info in says.items()} == {
        **{f"of_mother_{number}": ("mother", "some_copies", "absent", "mother", "genotypes") for number in range(5)},
        **{f"of_father_{number}": ("father", "absent", "some_copies", "father", "genotypes") for number in range(5)},
        "both_have_it": ("inherited", "some_copies", "some_copies", "mother", "phase"), "new": ("new", "absent", "absent", "father", "phase"),
        "new_and_unsure": ("new", "absent", "absent", "mother", "reads"), "not_looked": ("not_known", "not_known", "absent", "father", "phase"),
        "deletion": ("father", "absent", "some_copies", "father", "genotypes"), "insertion": ("new", "absent", "absent", None, None),
        "of_mother_on_X": ("mother", "some_copies", "no_copy", "mother", "karyotype"), "new_on_X": ("new", "absent", "no_copy", "mother", "karyotype")}
    assert {fields[2]: fields[6] for fields in lines if fields[6] != "PASS"} == {"new_and_unsure": "check"}, "A tier changed"

    with (results / "new_variants.tsv").open(newline="") as rows:
        new = [*csv.DictReader(rows, delimiter="\t")]
    assert {row["id"] for row in new} == {"new", "new_and_unsure", "insertion", "new_on_X"} and new[-1]["id"] == "new_and_unsure"
    # 10 reads of each copy go across a small variant. A large one also needs 500 bases on each side, which 7 or 8 of them have.
    numbers = {row["id"]: tuple(int(row[f"{person}_reads_{kind}"]) for person, kind in (("child", "with"), ("mother", "with"), ("mother", "reference"))) for row in new}
    large = numbers.pop("insertion")
    assert {*numbers.values()} == {(10, 0, 20)} and large[0] in (7, 8) and large[1] == 0 and large[2] in (14, 15, 16), (numbers, large)

    # The joint call of Sniffles2 has both large variants, and each is linked to its record.
    with (results / "joint_calls.tsv").open(newline="") as rows:
        joint = {row["records"]: (row["type"], row["child_genotype"], row["mother_reads_with"], int(row["father_reads_with"]) > 5) for row in csv.DictReader(rows, delimiter="\t")}
    assert joint == {"deletion": ("DEL", "0/1", "0", True), "insertion": ("INS", "0/1", "0", False)}

    # The ranking reads the same answers. Both large variants are in one gene, and nobody knows on which copy the new one is.
    ranked = {candidate["id"]: candidate for candidate in map(json.loads, (run.results / "S1/A3/annotation/candidate_ranking/candidates.jsonl").read_text().splitlines())}
    assert {name: (candidate["parents"]["origin"], candidate["parents"]["copy"], "new" in {reason["rule"] for reason in candidate["reasons"]}) for name, candidate in ranked.items()} == {
        "deletion": ("father", "father", False), "insertion": ("new", None, True)}
    assert [(partner["id"], partner["phase"], partner["parents_say"]) for partner in ranked["insertion"]["genes"][0]["partners"]] == [("deletion", "unknown", "unknown")]

    family = json.loads((results / "family.json").read_text())
    assert family["state"] == "compared" and [parent["consent"] for parent in family["parents"]] == [{"secondary_findings": True}, {"secondary_findings": False}]
    # These chromosomes are far too short to say whether three samples are of one family.
    assert json.loads((run.results / "families/F1/A3/check/check.json").read_text())["outcome"] == "not_checked"
    assert not [path for path in run.results.rglob("check.json") if "S1" in path.relative_to(run.results).parts], "The reviewers would see the check of the laboratory"
    assert_the_documents_have_the_family(run, images["clinical-report"], tmp_path)


def assert_the_documents_have_the_family(run, image, directory):
    """The review and the report read the files that the real tools wrote."""
    bundle = run.results / "S1/A3/review"
    review = Page((bundle / "review.html").read_text())
    assert {"insertion", "deletion"} <= {candidate["id"] for candidate in map(json.loads, (run.results / "S1/A3/annotation/candidate_ranking/candidates.jsonl").read_text().splitlines())}
    assert "Consent to findings about her that nobody asked for: yes." in review.row("Parents") and "Consent to findings about him that nobody asked for: no." in review.row("Parents")
    # The variant that does nothing known to a gene is no candidate. The page still shows it, with the reads of all three people.
    assert next(row for row in review.rows if row[0].startswith("chr1:7,300"))[3:] == ["10 / 10 / 0", "0 / 20 / 0 (missed: less than 0.01%)", "0 / 20 / 0 (missed: less than 0.01%)"]
    assert "The pipeline could not check whether these samples belong together." in review.sections["Comparison with the parents"]
    # Its place, in the reads of each person. A read of a parent says nothing about the run.
    copied = shutil.copytree(bundle, directory / "copied")
    for person in ("reads", "mother", "father"):
        lines = in_image(image, copied, f"samtools view {person}.bam chr1:7300-7300").splitlines()
        assert len(lines) >= 15 and ("RG:Z:" in lines[0]) == (person == "reads"), person
        assert {"HP", "PS", "NM"} <= {field[:2] for line in lines for field in line.split("\t")[11:]}, person

    with (bundle / "candidates.tsv").open(newline="") as rows:
        entries = {row["id"]: json.loads(row["entry_for_the_record"]) for row in csv.DictReader(rows, delimiter="\t", quoting=csv.QUOTE_NONE)}
    decisions = {"decision": "report", "comment": "It breaks GENE_B.", "about_question": True}
    record = json.loads((bundle / "unsigned.json").read_text()) | {
        "sample_id": "LAB-1", "conclusion": ["Both copies of GENE_B can be broken."], "signatures": SIGNATURES,
        "variants": [entries["insertion"] | decisions | {"name_parents": True}, entries["deletion"] | decisions | {"name_parents": False}]}
    run.write("reviews/S1.json", record)
    run.run()
    run.wait("report__S1.A3")
    report = Page((run.results / "S1/A3/report/report.html").read_text())
    insertion, deletion = (next(text for text in report.text_of("div") if text.startswith(f"GENE_B: {name}")) for name in ("Insertion of 200 bases, chr2:", "Deletion of 300 bases, chr2:"))
    assert "It can be new" in insertion and "The mother was looked at, and does not have it." in insertion
    assert not [word for word in ("mother", "father", "parent") if word in deletion], deletion
