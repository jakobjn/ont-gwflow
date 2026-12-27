"""The reads, the reference, and the session of IGV beside the review page, as real tools open them."""

import shutil
import xml.etree.ElementTree as ET

import review_files
from in_image import in_image

FLANK = review_files.LIMITS["flank_bases"]


def samtools(sample, command, directory=None):
    return in_image(sample.image, directory or sample.bundle, command)


def reads_at(sample, place, file="reads.bam", directory=None):
    return [line.split("\t") for line in samtools(sample, f"samtools view {file} {place}", directory).splitlines()]


def test_the_reads_of_a_shown_candidate_are_there_with_their_haplotypes(with_parents):
    samtools(with_parents, "samtools quickcheck reads.bam mother.bam father.bam")
    found, expected = reads_at(with_parents, "chr20:100123-100123"), samtools(with_parents, f"samtools view {with_parents.given.name}/S1.bam chr20:100123-100123 || true", with_parents.directory).splitlines()
    assert len(found) == len(expected) == 8
    assert {field for line in found for field in line if field.startswith("HP:")} == {"HP:i:1", "HP:i:2"}


def test_both_ends_of_a_structural_variant_and_the_mate_of_a_junction_are_there(with_parents):
    for place in ("chr4:400000-400000", "chr4:1300000-1300000", "chr22:120500-120500", "chr9:280100-280100"):
        assert reads_at(with_parents, place), place
    # The middle of the inversion was not cut out, and neither was a place of a candidate that the page does not show.
    assert reads_at(with_parents, "chr4:850000-850000") == []
    assert len(reads_at(with_parents, "chr4:850000-850000", "S1.bam", with_parents.given)) > 0
    row = next(row for row in with_parents.page.rows if row[0] == "Reads" and "chr22:120000-121000" in row[1])
    assert row[1] == "chr22:120000-121000 chr9:279600-280600 (copy this into the search box of IGV, which then shows the places side by side)"


def test_the_reads_of_both_parents_are_beside_a_new_variant(with_parents):
    for parent in ("mother", "father"):
        found = reads_at(with_parents, "chr20:100123-100123", f"{parent}.bam")
        assert len(found) == 8 and all(line[0].startswith(parent) for line in found)
        # The two copies are there. Which flow cell, time, pore, or barcode a read is from is not, and neither is any tag that nobody has thought of.
        assert {field[:2] for line in found for field in line[11:]} == {"HP", "PS", "NM"}
        header = samtools(with_parents, f"samtools view --header-only --no-PG {parent}.bam")
        assert {line.split("\t")[0] for line in header.splitlines()} == {"@HD", "@SQ"} and header.count("@SQ") == len(review_files.LENGTHS)


def test_the_reads_of_everybody_are_there_for_what_only_the_family_shows(with_parents):
    """A new variant that does nothing known to a gene, and a joint call without a record, are no candidates. The page lists them and asks for a look at the reads."""
    for place, name in ("chr9:5700-5700", "Can be new: chr9:5,700 G > A"), ("chr1:700000-700000", "Joint call: chr1:700,000-700,900"):
        for person in ("reads", "mother", "father"):
            assert reads_at(with_parents, place, f"{person}.bam"), (place, person)
        assert name in [region.get("description").partition(" ")[2] for region in ET.parse(with_parents.bundle / "session.xml").getroot().iter("Region")]
    # The 21st one is not in the table, so its reads are not there either.
    assert "chr9:19,000" not in with_parents.page.everything and "chr9:18,300" in with_parents.page.everything
    assert not [line for line in (with_parents.bundle / "places.bed").read_text().splitlines() if line.startswith("chr9\t") and int(line.split("\t")[1]) <= 19_000 <= int(line.split("\t")[2])]


def test_a_sample_without_parents_has_no_file_that_looks_like_one(alone):
    assert not list(alone.bundle.glob("mother.*")) and not list(alone.bundle.glob("father.*"))


def test_the_reference_has_every_position_and_only_the_bases_at_the_shown_places(with_parents):
    genome = review_files.genome(with_parents.invented.records)
    lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in (with_parents.bundle / "reference.fa.gz.fai").read_text().splitlines()}
    assert lengths == review_files.LENGTHS
    text = samtools(with_parents, "bgzip --decompress --stdout reference.fa.gz")
    written = {part.partition("\n")[0]: part.partition("\n")[2].replace("\n", "") for part in text.split(">")[1:]}
    places = [line.split("\t") for line in (with_parents.bundle / "places.bed").read_text().splitlines()]
    assert len(places) > 20
    for contig, sequence in genome.items():
        expected = bytearray(b"N" * len(sequence))
        for _, start, end in (place for place in places if place[0] == contig):
            expected[int(start):int(end)] = sequence[int(start):int(end)].encode()
        assert written[contig] == expected.decode(), contig
    assert (with_parents.bundle / "reference.fa.gz").stat().st_size < 60_000


def test_the_session_works_after_somebody_copied_the_directory(with_parents, tmp_path):
    """Only the files that the Task retains count. Every path is a name in the same directory. IGV finds an index beside its file, but takes an `index` of the session from its own directory."""
    bundle, copy = with_parents.bundle, tmp_path / "copy"
    copy.mkdir()
    for name in with_parents.outputs:
        shutil.copy(bundle / name, copy)
    session = ET.parse(copy / "session.xml").getroot()
    assert session.tag == "Session" and session.get("genome") == "reference.fa.gz" and (copy / "reference.fa.gz.gzi").exists()
    resources = session.findall("Resources/Resource")
    assert [resource.get("path") for resource in resources] == ["calls.vcf.gz", "genes.gff3", "reads.bam", "mother.bam", "father.bam"]
    assert all("/" not in resource.get("path") and resource.get("index") is None for resource in resources)
    for name in ("calls.vcf.gz.tbi", "genes.gff3", "reads.bam.bai", "mother.bam.bai", "father.bam.bai"):
        assert (copy / name).exists(), name
    samtools(with_parents, "samtools quickcheck reads.bam; tabix calls.vcf.gz chr20:100123-100123 | grep -q small_1; samtools faidx reference.fa.gz chr20:100000-100100", copy)


def test_the_session_names_every_place_with_a_number_in_front(with_parents):
    regions = ET.parse(with_parents.bundle / "session.xml").getroot().findall("Regions/Region")
    assert {region.get("description") for region in regions if region.get("chromosome") == "chr20" and region.get("start") == str(100_122 - FLANK)} >= {"1 KCNQ2 c.821C>T (p.Thr274Met)"}
    assert all(region.get("description")[0].isdigit() and 0 <= int(region.get("start")) < int(region.get("end")) for region in regions)


def test_text_from_outside_cannot_change_the_session(hostile):
    text = (hostile.bundle / "session.xml").read_text()
    session = ET.fromstring(text)
    assert {element.tag for element in session.iter()} == {"Session", "Resources", "Resource", "Regions", "Region"}
    assert "\u202e" not in text and "\x07" not in text and "&lt;html&gt;" in text
    # IGV reads a name that starts with this tag as markup.
    assert not any(region.get("description").lower().startswith("<html>") for region in session.iter("Region"))


def test_the_genes_and_calls_around_a_place_are_there(with_parents):
    genes = (with_parents.bundle / "genes.gff3").read_text()
    assert "gene_name=KCNQ2" in genes and "gene_name=GRIN2A" not in genes.replace("ENSG_GRIN2A", "")
    calls = samtools(with_parents, "bgzip --decompress --stdout calls.vcf.gz")
    assert "\tsmall_1\t" in calls and "\tmosaic_1\t" in calls and "\tquiet_1\t" not in calls


def test_a_sample_without_a_candidate_has_a_session_that_opens(empty):
    samtools(empty, "samtools quickcheck reads.bam; samtools faidx reference.fa.gz chr1:1-1")
    assert ET.parse(empty.bundle / "session.xml").getroot().get("locus") == "chr1:1-1"


def test_a_place_that_the_reference_does_not_have_is_told(sample):
    invented = review_files.nothing()
    invented.finding("repeats", "OTHER", "Length of another repeat", "repeat_length", "It is long.", [("chrOTHER", 5, 10)], points=1)
    lost = sample(invented, reads=False)
    assert "No reads were cut out, because the reference does not have the place. Open the result haplotag/bam" in lost.page.sections["Special analyses"]
