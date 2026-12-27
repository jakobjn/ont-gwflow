"""What the phased callset and the haplotagged alignment say. The man is invented, so the copy of each variant is known."""

import gzip
import json
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import pytest
from in_image import in_image
from karyotype_documents import karyotype
from synthetic_haplotypes import GENOME, PAR, Copy, Man, deletion, reads, write_alignment

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PACKAGE = "gwflow-ont-longphase"
MAN = Man()
SAMPLE = "S1/A3"


@pytest.fixture
def start(run_directory, runtime_image):
    """Start the Tasks, or those that are selected. `changed` replaces text in the files of the example."""
    def start(*selector, changed=(), files=()):
        texts = {name: (EXAMPLE / name).read_text() for name in ("profile.toml", "workflow.py")}
        for before, after in changed:
            assert any(before in text for text in texts.values()), before
            texts = {name: text.replace(before, after) for name, text in texts.items()}
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image(PACKAGE)}, cores=4, memory="4g", files=texts | dict(files))
        run.run(*selector)
        return run
    return start


@pytest.fixture
def phase(start):
    def phase(*selector, **options):
        run = start(*selector, **options)
        run.wait(*selector)
        return run.results / SAMPLE
    return phase


def vcf(path):
    """The header and the records of a VCF file. A record is its fields, with INFO and the values of the sample as dictionaries."""
    with gzip.open(path, "rt") as lines:
        lines = [line.rstrip("\n") for line in lines]
    records = []
    for line in lines:
        if not line.startswith("#"):
            *fields, info, keys, values = line.split("\t")
            records.append((*fields, dict(item.partition("=")[::2] for item in info.split(";")), dict(zip(keys.split(":"), values.split(":"), strict=True))))
    return [line for line in lines if line.startswith("#")], records


def phased(results):
    """The genotype and the phase set of each phased record, by its name, and the reason of each record that has none."""
    _, records = vcf(results / "phase/phased.vcf.gz")
    return ({name: (call["GT"], (chromosome, call["PS"])) for chromosome, _, name, *_, call in records if "|" in call["GT"]},
            {name: info["UNPHASED"] for _, _, name, *_, info, _ in records if "UNPHASED" in info})


def assert_blocks_are_right(found):
    """Within a block, the first number of each genotype must stand for one copy of the man."""
    copies = defaultdict(set)
    for name, (genotype, block) in found.items():
        copies[block].add(MAN.truth[name] if genotype == "1|0" else 3 - MAN.truth[name])
    assert all(len(found) == 1 for found in copies.values()), copies


def test_every_record_is_in_the_phased_callset(phase):
    results = phase()
    found, unphased = phased(results)
    assert unphased == MAN.unphased
    assert found.keys() == MAN.truth.keys()
    assert_blocks_are_right(found)
    blocks = Counter(chromosome for chromosome, _ in {block for _, block in found.values()})
    # No read reaches across the gap of chr1. The two sides of chr2 are one block, because of the methylation.
    assert blocks == {"chr1": 2, "chr2": 1, "chrX": 1}
    beside = {name: {found[other][1] for other in others} for name, others in {
        "before": ("chr1_1001", "sv_deletion", "small_deletion", "small_insertion", "chr1_14001"), "after": ("chr1_20001", "sv_insertion", "chr1_32501")}.items()}
    assert [len(block) for block in beside.values()] == [1, 1] and beside["before"] != beside["after"]

    # Nothing else in a record changes.
    _, before = vcf(EXAMPLE / "calls.vcf.gz")
    _, after = vcf(results / "phase/phased.vcf.gz")
    for old, new in zip(before, after, strict=True):
        assert new[:7] == old[:7]
        assert {name: value for name, value in new[7].items() if name not in ("UNPHASED", "PHASE_VOTES")} == old[7]
        assert {name: value for name, value in new[8].items() if name not in ("GT", "PS")} == {name: value for name, value in old[8].items() if name not in ("GT", "PS")}
        assert sorted(new[8]["GT"].replace("|", "/").split("/")) == sorted(old[8]["GT"].replace("|", "/").split("/"))
        assert (new[8].get("PS", ".") != ".") == ("|" in new[8]["GT"])


def table(path):
    """The rows of a table by the value in the column `key`."""
    names, *rows = [line.lstrip("#").split("\t") for line in path.read_text().splitlines()]
    return [dict(zip(names, row, strict=True)) for row in rows]


def genes(results):
    return {row["gene_name"]: tuple(row[name] for name in ("state", "heterozygous", "phased", "blocks", "largest_block", "not_tried", "no_genotype"))
            for row in table(results / "phase/genes.tsv")}


def test_what_is_phased_adds_up_for_each_gene_and_for_the_sample(phase):
    """All numbers are counted by hand from the variants of the man."""
    results = phase()
    assert [tuple(row.values()) for row in table(results / "phase/blocks.bed")] == [
        ("chr1", "1000", "14001", "1001", "27"), ("chr1", "20000", "32501", "20001", "25"), ("chr2", "1000", "28501", "1001", "29"), ("chrX", "1000", "4501", "1001", "8")]
    assert genes(results) == {
        "BOTH1": ("complete", "6", "6", "1", "6", "0", "0"),
        "GAP1": ("partial", "5", "5", "2", "3", "0", "0"),
        "TIER1": ("none", "2", "1", "1", "1", "1", "0"),
        "FAR2": ("complete", "4", "4", "1", "4", "0", "0"),
        "ALONE3": ("nothing_to_phase", "1", "0", "0", "0", "0", "0"),
        "NONE3": ("nothing_to_phase", "0", "0", "0", "0", "0", "0"),
        "ONEX": ("not_two_copies", "2", "0", "0", "0", "2", "0"),
        "PARX": ("partial", "9", "8", "1", "8", "0", "0"),
        "EVENT1": ("nothing_to_phase", "1", "1", "1", "1", "0", "0"),
        "OPEN1": ("complete", "3", "3", "1", "3", "0", "2"),
        "SAME1": ("partial", "3", "2", "1", "2", "1", "0"),
    }
    row, = [row for row in table(results / "phase/genes.tsv") if row["gene_name"] == "FAR2"]
    assert (row["contig"], row["start"], row["end"], row["gene_type"], row["weakest_link"]) == ("chr2", "8399", "23600", "lncRNA", "700")
    assert row["gene_id"].startswith("ENSG")
    metrics = json.loads((results / "phase/metrics.json").read_text())
    none = dict.fromkeys(("tier", "genotype", "copies", "bases", "type", "length", "position", "no_link", "nothing_to_phase"), 0)
    assert metrics == {
        "schema_version": 1,
        "variants": {"small": none | {"phased": 87, "tier": 1, "genotype": 1, "copies": 2, "bases": 1, "type": 1, "position": 1, "no_link": 4, "nothing_to_phase": 2},
                     "large": none | {"phased": 2, "genotype": 2, "length": 1}},
        "blocks": {"count": 4, "bases": 56504, "n50": 13001},
        "genes": {"all": {"complete": 3, "partial": 3, "none": 1, "nothing_to_phase": 3, "not_two_copies": 1},
                  "protein_coding": {"complete": 2, "partial": 3, "none": 1, "nothing_to_phase": 3, "not_two_copies": 1}},
    }
    _, records = vcf(EXAMPLE / "calls.vcf.gz")
    assert sum(sum(counts.values()) for counts in metrics["variants"].values()) == len(records)


def alignments(image, directory, path):
    """Each alignment by the name of its read, as its fixed fields and its tags, and the header."""
    text = in_image(image, directory, f"samtools view --no-PG --with-header {path}").splitlines()
    header = [line for line in text if line.startswith("@")]
    rows = [line.split("\t") for line in text if not line.startswith("@")]
    found = {row[0]: (tuple(row[1:11]), {tag[:2]: tag[5:] for tag in row[11:]}) for row in rows}
    assert len(found) == len(rows)
    return header, found


@pytest.fixture
def tagged(runtime_image, tmp_path):
    """The alignment before and after the tagging. The files are copied, because the image sees no memory file system."""
    def tagged(results, before=EXAMPLE / "alignment.bam"):
        directory = Path(tempfile.mkdtemp(dir=tmp_path))
        shutil.copy(before, directory / "before.bam")
        for name in ("haplotagged.bam", "haplotagged.bam.bai"):
            shutil.copy(results / "haplotag" / name, directory)
        image = runtime_image(PACKAGE)
        in_image(image, directory, "samtools quickcheck haplotagged.bam; samtools idxstats haplotagged.bam")
        return alignments(image, directory, "before.bam"), alignments(image, directory, "haplotagged.bam")
    return tagged


def end_of(fields):
    """The position after the last base of an alignment."""
    return int(fields[2]) + sum(int(length) for length, letter in re.findall("([0-9]+)([MIDNSHP=X])", fields[4]) if letter in "MDN=X")


HAPLOTYPE_TAGS = "HP", "PS", "PQ"


def test_the_haplotagged_alignment_keeps_everything_and_adds_the_haplotype(phase, tagged):
    results = phase()
    (old_header, old), (header, new) = tagged(results)
    assert [line for line in header if not line.startswith("@PG")] == [line for line in old_header if not line.startswith("@PG")]
    assert new.keys() == old.keys() and len([name for name in new if name.startswith("unmapped")]) == 2
    for name, (fields, tags) in old.items():
        assert new[name][0] == fields
        assert {tag: value for tag, value in new[name][1].items() if tag not in HAPLOTYPE_TAGS} == tags
        assert name.startswith("unmapped") or {"MM", "ML", "MN"} <= tags.keys()

    # In each block, all reads of one copy of a chromosome have the same haplotype, and it is the one of their variants.
    found, _ = phased(results)
    first_copy = {block: MAN.truth[name] if genotype == "1|0" else 3 - MAN.truth[name] for name, (genotype, block) in found.items()}
    haplotypes = Counter()
    for name, (_, tags) in new.items():
        if "HP" in tags:
            chromosome, copy, _ = name.split("_")
            assert int(tags["HP"]) == (1 if int(copy) == first_copy[chromosome, tags["PS"]] else 2), name
            haplotypes[chromosome, copy] += 1
        else:
            assert not {"PS", "PQ"} & tags.keys()
    # A read has a haplotype if it covers a small variant that has a phase. So a read of the only copy of a chromosome has none.
    places = defaultdict(list)
    for chromosome, position, name, *_, info, _ in vcf(results / "phase/phased.vcf.gz")[1]:
        if name in found and "SVTYPE" not in info:
            places[chromosome].append(int(position))
    covering = Counter(tuple(name.split("_")[:2]) for name, (fields, _) in old.items() if any(int(fields[2]) <= place < end_of(fields) for place in places[fields[1]]))
    assert haplotypes == covering and covering.keys() == {("chr1", "1"), ("chr1", "2"), ("chr2", "1"), ("chr2", "2"), ("chrX", "1"), ("chrX", "2")}
    metrics = json.loads((results / "haplotag/metrics.json").read_text())
    assert metrics == {"schema_version": 1, "alignments": {"tagged": haplotypes.total(), "several_blocks": 0, "untagged": len(new) - haplotypes.total()}}


HAPLOTAG = "haplotag__S1.A3"
OWN_CALLSET = [('phased.outputs["vcf"], phased.outputs["tbi"]', '"own.vcf.gz", "own.vcf.gz.tbi"')]


@pytest.fixture
def own_files(runtime_image, tmp_path):
    """The alignment of other records, and a phased callset with the true phase. `block` gives the block of a variant on chr1."""
    def own_files(records, block):
        image = runtime_image(PACKAGE)
        write_alignment(image, tmp_path, GENOME, records)
        lines = [line for line in MAN.callset().splitlines() if line.startswith("##")]
        lines += ['##INFO=<ID=UNPHASED,Number=1,Type=String,Description="Why the variant has no phase">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
        for chromosome, start, name, ref, alt, *_ in sorted(MAN.records, key=lambda record: record[1]):
            if chromosome == "chr1" and name in MAN.truth and not name.startswith("sv_"):
                genotype = "1|0" if MAN.truth[name] == 1 else "0|1"
                lines.append("\t".join([chromosome, str(start + 1), name, ref, alt, ".", "PASS", ".", "GT:PS", f"{genotype}:{block(start)}"]))
        (tmp_path / "own.vcf").write_text("\n".join([*lines, ""]))
        in_image(image, tmp_path, "bgzip --force own.vcf; tabix --force --preset vcf own.vcf.gz")
        return {name: tmp_path / name for name in ("own.vcf.gz", "own.vcf.gz.tbi", "alignment.bam", "alignment.bam.bai")}
    return own_files


def test_a_haplotype_never_reaches_into_another_block(phase, tagged, own_files):
    """Haplotype 1 of one block can be haplotype 2 of the next one.

    The read `skipping` has a deletion where the only variant of its first block is. LongPhase alone gives it the haplotype of the second block with the name of
    the first one.
    """
    second = 7750
    records = MAN.alignments()
    skipping = Copy(GENOME["chr1"], [*MAN.copies["chr1"][0], deletion(GENOME["chr1"], 7495, 10)])
    records["chr1"] += [[f"skipping_{read[0]}", *read[1:]] for read in reads("chr1_1", skipping, 5000, 5000, start=7450, end=12450)]
    files = own_files(records, block=lambda start: 1001 if start < second else second + 1)
    (_, old), (_, new) = tagged(phase(HAPLOTAG, changed=OWN_CALLSET, files=files), before=files["alignment.bam"])
    blocks = defaultdict(set)
    small = [start for chromosome, start, name, *_ in MAN.records if chromosome == "chr1" and name in MAN.truth and not name.startswith("sv_")]
    for name, (fields, tags) in new.items():
        if fields[1] == "chr1":
            covered = [start for start in small if int(fields[2]) - 1 <= start < end_of(fields) - 1]
            sides = {"1001" if start < second else str(second + 1) for start in covered}
            blocks[len(sides)].add(tags.get("PS"))
            assert tags.get("PS") == (sides.pop() if len(sides) == 1 else None), name
    assert blocks == {0: {None}, 1: {"1001", str(second + 1)}, 2: {None}}


def test_no_old_tag_is_taken_for_a_new_one(phase, tagged, own_files):
    """LongPhase leaves the tags of an earlier run on the reads that it does not look at."""
    records = MAN.alignments()
    name, _, position, _, *rest = next(read for read in records["chr1"] if read[2] > 2000)
    old_tags = ["HP:i:2", "PS:i:77", "PQ:i:9"]
    records["chr1"] += [["old_unclear", 0, position, 0, *rest, *old_tags], ["old_secondary", 256, position, 60, *rest, *old_tags], ["old_judged", 0, position, 60, *rest, *old_tags]]
    files = own_files(records, block=lambda start: 1001)
    _, (_, new) = tagged(phase(HAPLOTAG, changed=OWN_CALLSET, files=files), before=files["alignment.bam"])
    tags = {read: tuple(new[read][1].get(tag) for tag in HAPLOTYPE_TAGS) for read in ("old_unclear", "old_secondary", "old_judged")}
    assert tags["old_unclear"] == tags["old_secondary"] == (None, None, None)
    assert tags["old_judged"][:2] == ("1" if name.startswith("chr1_1") else "2", "1001")


PHASE = "phase__S1.A3"


def test_without_methylation_the_blocks_are_shorter(phase):
    results = phase(PHASE, changed=[("use_methylation = true", "use_methylation = false")])
    found, _ = phased(results)
    assert found["chr2_9001"][1] != found["chr2_23001"][1]
    assert_blocks_are_right(found)
    assert genes(results)["FAR2"][:5] == ("partial", "4", "4", "2", "2")


def test_the_settings_decide_what_is_phased(phase):
    found, unphased = phased(phase(PHASE, changed=[('tiers = ["PASS"]', 'tiers = ["PASS", "check"]'), ("max_sv_length = 250", "max_sv_length = 300")]))
    expected = {name: why for name, why in MAN.unphased.items() if name not in ("one_tier", "sv_too_long")}
    assert unphased == expected and found.keys() == MAN.truth.keys() | {"one_tier", "sv_too_long"}
    copies = {"one_tier": 1, "sv_too_long": 1, "chr1_1001": MAN.truth["chr1_1001"], "chr1_20001": MAN.truth["chr1_20001"]}
    for name, other in (("one_tier", "chr1_1001"), ("sv_too_long", "chr1_20001")):
        assert found[name][1] == found[other][1] and (found[name][0] == found[other][0]) == (copies[name] == copies[other])


@pytest.mark.parametrize("copies, on_two_copies, genes_not_on_two", [
    ({"sexes": "XY", "chr2": 3}, {"chr1", "par"}, {"FAR2", "ONEX"}),
    ({"sexes": "XX"}, {"chr1", "chr2", "par", "chrX"}, set()),
    ({"sexes": "XXY"}, {"chr1", "chr2", "chrX"}, {"PARX"}),  # Three copies of the pseudoautosomal regions
    ({"sexes": "not_confident"}, {"chr1", "chr2"}, {"PARX", "ONEX"}),
    ({"sexes": "XX", "chr2": 2.6}, {"chr1", "chr2", "par", "chrX"}, set()),  # An autosome without a clear number counts as two, like for the callers.
], ids=["trisomy", "woman", "XXY", "unclear sex chromosomes", "unclear autosome"])
def test_only_two_copies_are_phased(phase, copies, on_two_copies, genes_not_on_two):
    """Three copies do not fit into two haplotypes, and nothing is assumed about sex chromosomes that are not clear."""
    results = phase(PHASE, files={"karyotype.json": json.dumps(karyotype(**copies))})
    _, records = vcf(results / "phase/phased.vcf.gz")
    for chromosome, position, *_, info, call in records:
        if sorted(re.split("[/|]", call["GT"])) == ["0", "1"] and info.get("UNPHASED") != "tier":
            place = "par" if chromosome == "chrX" and int(position) <= PAR["chrX"][1] else chromosome
            assert (info.get("UNPHASED") != "copies") == (place in on_two_copies | {"chr3"}), (chromosome, position)
    assert {gene for gene, row in genes(results).items() if row[0] == "not_two_copies"} == genes_not_on_two


def weakest_links(results):
    return {row["gene_name"]: row["weakest_link"] for row in table(results / "phase/genes.tsv")}


def test_a_weak_link_shows_in_the_gene(phase, runtime_image, tmp_path):
    """Half of the reads across a place come from molecules that change to the other copy there. LongPhase makes one block all the same, and here the order is wrong."""
    links = weakest_links(phase(PHASE))
    # Eleven earlier variants, one at the beginning of the second block, and nothing to link
    assert (links["BOTH1"], links["GAP1"], links["ALONE3"]) == ("220", "20", ".")
    write_alignment(runtime_image(PACKAGE), tmp_path, GENOME, MAN.alignments(switch=11700))
    results = phase(PHASE, files={name: tmp_path / name for name in ("alignment.bam", "alignment.bam.bai")})
    found, _ = phased(results)
    before, after = (found[name][0] == ("1|0" if MAN.truth[name] == 1 else "0|1") for name in ("chr1_11501", "chr1_12001"))
    assert found["chr1_11501"][1] == found["chr1_12001"][1] and before != after
    assert weakest_links(results)["BOTH1"] == "20"


def cut(path, marker_only=False):
    """A file whose end is missing."""
    content = path.read_bytes()
    return content[:-28] if marker_only else content[:len(content) // 2]


def of_another_sample(image, directory):
    (directory / "calls.vcf").write_text(MAN.callset().replace("\tFORMAT\tS1\n", "\tFORMAT\tS2\n"))
    in_image(image, directory, "bgzip calls.vcf")
    return directory / "calls.vcf.gz"


@pytest.mark.parametrize("task, files, changed, message", [
    ("phase", lambda *_: {"alignment.bam": cut(EXAMPLE / "alignment.bam")}, [], "failed, or could not read the whole alignment"),
    ("phase", lambda *_: {"calls.vcf.gz": cut(EXAMPLE / "calls.vcf.gz", marker_only=True)}, [], "The callset is incomplete: it has no end marker"),
    ("phase", lambda *place: {"calls.vcf.gz": of_another_sample(*place)}, [], "The callset is not of this sample alone"),
    ("phase", lambda *_: {"genes.gff3.gz": gzip.compress(b"##gff-version 3\n")}, [], "The annotation has no gene on a contig of the reference"),
    ("haplotag", lambda *_: {}, [('phased.outputs["vcf"], phased.outputs["tbi"]', '"calls.vcf.gz", "calls.vcf.gz.tbi"')], "The callset is not one of longphase_phase"),
], ids=["cut alignment", "cut callset", "another sample", "no genes", "callset without a phase"])
def test_a_wrong_file_stops_the_job(start, runtime_image, tmp_path, task, files, changed, message):
    run = start(f"{task}__S1.A3", files=files(runtime_image(PACKAGE), tmp_path), changed=changed)
    assert run.gwflow("wait", f"{task}__S1.A3", "--interval", "1", check=False).returncode
    logs = run.failure_logs()
    assert message in logs and "chr1" not in logs


def test_no_read_can_get_lost(start, runtime_image, own_files, tmp_path):
    """LongPhase writes only the reads of the contigs that it knows, and succeeds. Here, the alignment has one that the reference does not have."""
    files = own_files(MAN.alignments(), block=lambda start: 1001)
    (tmp_path / "other").mkdir()
    write_alignment(runtime_image(PACKAGE), tmp_path / "other", GENOME | {"decoy": GENOME["chr3"]}, MAN.alignments() | {"decoy": reads("decoy", Copy(GENOME["chr3"], []), 3000, 1000)})
    files |= {name: tmp_path / "other" / name for name in ("alignment.bam", "alignment.bam.bai")}
    run = start(HAPLOTAG, files=files, changed=OWN_CALLSET)
    assert run.gwflow("wait", HAPLOTAG, "--interval", "1", check=False).returncode
    assert "another number of reads than the alignment" in run.failure_logs()
