"""The real VEP on real genes, without a network.

data/ has GRCh38 and GENCODE 50 for SOD1, for the exons of KCNE1, which is on the reverse strand, and for the whole mitochondrial genome. The names of the known variants are those of ClinVar, OMIM, and MITOMAP.
"""

import gzip
import json
from pathlib import Path

import integrated_files as files
import pytest
from containers import without_network
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import deletion, depth_deletion, record

DATA = Path(__file__).with_name("data")
GENOME = gzip.decompress((DATA / "genome.fa.gz").read_bytes()).decode()
SOD1, KCNE1 = 31_658_999, 34_435_998  # The place in the excerpt is this much less than the one in GRCh38.
CONTIGS = {"chr21": 76_302, "chrM": 16_569, "chrUn_1": 1000}
MITO = {"zygosity": "mitochondrial", "copies": "many", "genotype": "./.", "SHARE": "0.4"}


def index(genome):
    """The index of a FASTA file with 60 bases in each line."""
    lines, offset = [], 0
    for part in genome.split(">")[1:]:
        name, _, sequence = part.partition("\n")
        offset += len(name) + 2
        lines.append(f"{name}\t{len(sequence.replace(chr(10), ''))}\t{offset}\t60\t61\n")
        offset += len(sequence)
    return "".join(lines)


class Result:
    def __init__(self, directory):
        self.summary = json.loads((directory / "vep.json").read_text())
        self.lines = {line["id"]: line for line in files.json_lines(directory / "vep.jsonl.gz")}
        assert schema_problems(self.summary, ANNOTATION_SCHEMA) == [] and [problem for line in self.lines.values() for problem in schema_problems(line, LINE_SCHEMA)] == []

    def best(self, name, gene):
        """The effect in the transcript of MANE Select, or in the only one that VEP chose."""
        found = [effect for effect in self.lines[name]["transcripts"] if effect["gene_name"] == gene and effect["choice"] in ("mane_select", "canonical")]
        return min(found, key=lambda effect: effect["choice"] == "canonical")


@pytest.fixture
def annotate(run_directory, runtime_image):
    def annotate(wait=True, env={}, given={}, **samples):
        given = {"samples.json": [*samples], "genome.fa": GENOME, "genome.fa.fai": index(GENOME), "genes.gff3.gz": DATA / "genes.gff3.gz", "unused": "unused"} | given
        given |= {f"{sample}/integrated.vcf.gz": files.callset(records, CONTIGS) if isinstance(records, list) else records for sample, records in samples.items()}
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-vep")} | env, cores=2, memory="16g")
        run.run()
        if wait:
            run.wait()
            return run, {sample: Result(run.results / sample) for sample in samples}
        return run
    return annotate


def test_known_variants_get_their_known_names_without_a_network(annotate, tmp_path):
    path, networks = without_network(tmp_path)
    known = {
        "SOD1 D91A": record("chr21", 31_667_290 - SOD1, "A>C", name="D91A"), "SOD1 A5V": record("chr21", 31_659_783 - SOD1, "C>T", name="A5V", tier="check"),
        "KCNE1 D85N": record("chr21", 34_449_382 - KCNE1, "C>T", name="D85N"), "SOD1 splice": record("chr21", 31_663_789 - SOD1, "G>T", name="splice"),
        # One base of a run. VCF has the first one of the contig, and HGVS the last one of the transcript, which is the same one on the reverse strand.
        "SOD1 run": record("chr21", 31_668_692 - SOD1, "CT>C", name="run"), "KCNE1 run": record("chr21", 34_447_534 - KCNE1, "TA>T", name="reverse_run"),
        "two bases": record("chr21", 31_667_291 - SOD1, "CA>TT", name="two_bases"), "MT-TL1": record("chrM", 3243, "A>G", name="m3243", **MITO), "MT-ATP6": record("chrM", 8993, "T>G", name="m8993", **MITO),
        "MT-ND4": record("chrM", 11_778, "G>A", name="m11778", **MITO), "code": record("chrM", 3564, "A>G", name="tga", **MITO), "stop": record("chrM", 7445, "A>G", name="m7445", **MITO),
        # A breakend with its mate on another contig makes VEP forget genes near it, unless it gets both ends as records of their own.
        "to chrM": record("chr21", 31_661_000 - SOD1, "N>N[chrM:3260[", SVTYPE="BND", name="to"), "from chrM": record("chrM", 3260, f"N>]chr21:{31_661_000 - SOD1}]N", SVTYPE="BND", name="from", **MITO)}
    _, found = annotate(env={"PATH": path}, S1=[*known.values()])
    assert networks.read_text().split() == ["lo"] * 3
    result = found["S1"]
    fields = "transcript_id", "consequences", "hgvsc", "hgvsp", "hgvs_offset", "protein_position"
    genes = {"D91A": "SOD1", "A5V": "SOD1", "D85N": "KCNE1", "splice": "SOD1", "run": "SOD1", "reverse_run": "KCNE1", "two_bases": "SOD1", "m3243": "MT-TL1", "m8993": "MT-ATP6", "m11778": "MT-ND4", "tga": "MT-ND1",
             "m7445": "MT-CO1"}
    sod1, kcne1 = "ENST00000270142.11", "ENST00000399286.3"
    assert {name: tuple(result.best(name, gene)[field] for field in fields) for name, gene in genes.items()} == {
        "D91A": (sod1, ["missense_variant"], "c.272A>C", "p.(Asp91Ala)", 0, "91"), "A5V": (sod1, ["missense_variant"], "c.14C>T", "p.(Ala5Val)", 0, "5"),
        "D85N": (kcne1, ["missense_variant"], "c.253G>A", "p.(Asp85Asn)", 0, "85"), "splice": (sod1, ["splice_acceptor_variant"], "c.73-1G>T", None, 0, None),
        "run": (sod1, ["3_prime_UTR_variant"], "c.*119del", None, 4, None), "reverse_run": (kcne1, ["3_prime_UTR_variant"], "c.*1710del", None, 0, None),
        "two_bases": (sod1, ["stop_gained"], "c.273_274delinsTT", "p.(Lys92Ter)", 0, "91-92"),
        "m3243": ("ENST00000386347.1", ["non_coding_transcript_exon_variant"], "n.14A>G", None, 0, None), "m8993": ("ENST00000361899.2", ["missense_variant"], "c.467T>G", "p.(Leu156Arg)", 0, "156"),
        "m11778": ("ENST00000361381.2", ["missense_variant"], "c.1019G>A", "p.(Arg340His)", 0, "340"),
        # TGA is no stop in mitochondria, and AGA is one.
        "tga": ("ENST00000361390.2", ["synonymous_variant"], "c.258A>G", "p.(Trp86=)", 0, "86"), "m7445": ("ENST00000361624.2", ["stop_retained_variant"], "c.1542A>G", "p.(Ter514=)", 0, "514")}
    assert result.best("D91A", "SOD1") | {"gene_id": "ENSG00000142168.17", "choice": "mane_select", "exon": "4/5", "intron": None} == result.best("D91A", "SOD1") and result.best("splice", "SOD1")["intron"] == "1/4"
    assert result.best("m3243", "MT-TL1")["choice"] == "canonical" and {effect["choice"] for effect in result.lines["A5V"]["transcripts"]} == {"mane_select", None}


def test_every_record_is_answered_or_named_with_the_reason(annotate):
    long, short = "ACGT" * 5000, "ACGT" * 25
    whole = (31_659_500 - SOD1, 31_669_000 - SOD1)
    records = [
        deletion("chr21", *whole, name="gene"), depth_deletion("chr21", *whole), deletion("chr21", 31_660_000 - SOD1, 31_660_500 - SOD1, name="intron"),
        record("chr21", 31_667_300 - SOD1, f"T>T{short}", name="insertion", SVTYPE="INS", END=31_667_300 - SOD1, SVLEN=100), record("chr21", 31_667_301 - SOD1, f"T>T{long}", name="long", SVTYPE="INS", END=31_667_301 - SOD1, SVLEN=20_000),
        record("chr21", 31_662_500 - SOD1, SVTYPE="DUP", END=31_667_350 - SOD1, SVLEN=4850, name="dup"), record("chr21", 31_662_600 - SOD1, SVTYPE="INV", END=31_667_350 - SOD1, SVLEN=4750, name="inv"),
        record("chr21", 31_661_000 - SOD1, "N>N[chrM:3260[", SVTYPE="BND", name="bnd"), record("chrM", 5000, SVTYPE="DEL", END=9000, SVLEN=-4000, name="mt_del", **MITO),
        # VEP leaves out what has more than 10 million bases, unless it is told not to.
        deletion("chr21", 40_000, 20_000_000, name="huge"), record("chr21", 10_300, name="between"), record("chr21", 9000, "A>*", name="star"),
        record("chr21", 31_667_302 - SOD1, f"T>T{'ACG' * 100}", name="long_name", SVTYPE="INS", END=31_667_302 - SOD1, SVLEN=300), record("chrUn_1", 500, name="unplaced"), record("chr21", 40_000, "N>G", name="unknown_base"),
        record("chrUn_1", 600, f"N>N]chr21:{31_667_300 - SOD1}]", SVTYPE="BND", name="from_unplaced"), record("chrUn_1", 700, "N>N[chrUn_1:800[", SVTYPE="BND", name="bnd_unplaced"), record("chr21", 10_350, "N>N.", SVTYPE="BND", name="single")]
    _, found = annotate(S1=records, S2=[])
    result = found["S1"]
    effects = {name: result.best(name, gene)["consequences"] for name, gene in {
        "gene": "SOD1", f"depth_DEL_chr21_{whole[0]}_{whole[1]}": "SOD1", "intron": "SOD1", "insertion": "SOD1", "long": "SOD1", "dup": "SOD1", "inv": "SOD1", "bnd": "SOD1"}.items()}
    assert effects == {
        "gene": ["transcript_ablation"], f"depth_DEL_chr21_{whole[0]}_{whole[1]}": ["transcript_ablation"], "intron": ["intron_variant"], "insertion": ["frameshift_variant"],
        "long": ["feature_elongation", "coding_sequence_variant"], "dup": ["feature_elongation", "coding_sequence_variant", "intron_variant"], "inv": ["coding_sequence_variant", "intron_variant"],
        "bnd": ["feature_truncation", "intron_variant"]}
    # A breakend hits a gene at each of its two ends, and a deletion of chrM can remove several.
    assert [(gene, result.best("bnd", gene)["exon"], result.best("bnd", gene)["intron"]) for gene in ("SOD1", "MT-TL1")] == [("SOD1", None, "1/4"), ("MT-TL1", "1/1", None)]
    assert result.best("from_unplaced", "SOD1")["exon"] == "4/5" and {"MT-CO1", "MT-ATP6"} <= {effect["gene_name"] for effect in result.lines["mt_del"]["transcripts"]}
    assert result.best("huge", "KCNE1")["consequences"] and result.best("insertion", "SOD1")["hgvsc"].startswith("c.") and len(result.best("insertion", "SOD1")["hgvsc"]) < 200
    assert result.best("long", "SOD1")["hgvsc"] is None and result.best("long_name", "SOD1")["hgvsc"] is None and result.best("dup", "SOD1")["protein_position"] is None
    summary = result.summary
    assert (summary["records"], summary["given"], summary["annotated"], summary["nothing"]) == (18, 16, 13, 2) and not {"between", "single"} & {*result.lines}
    assert [(entry["state"], entry["reason"], entry["ids"]) for entry in summary["left_out"]] == [
        ("no_answer", "VEP left it out of its result, and gives no reason.", ["star"]), ("not_given", "GENCODE has no gene on this contig.", ["unplaced", "bnd_unplaced"])]
    assert (summary["tool"], summary["version"], summary["databases"], summary["reads_genotypes"]) == ("vep", "116.3", ["fasta", "genes_gff3"], False)
    assert any("SIFT" in text for text in summary["limitations"])
    assert (found["S2"].summary["records"], found["S2"].lines) == (0, {})


def copied(first, last, at, name):
    """The bases from `first` to `last` a second time, as most callers write a short duplication: an insertion at any place of the original."""
    bases = GENOME.split(">")[1].partition("\n")[2].replace("\n", "")
    return record("chr21", at, f"{bases[at - 1]}>{bases[at - 1]}{bases[at:last]}{bases[first - 1:at]}", name=name, SVTYPE="INS", END=at, SVLEN=last - first + 1, DUPLICATED=f"{first},{last}")


def test_an_insertion_that_is_a_second_copy_of_an_exon_changes_the_exon(annotate):
    """The insertion alone is in an intron. A copy inside of an exon still says what its bases do to the protein."""
    exon = (31_667_258 - SOD1, 31_667_375 - SOD1)
    calls = [copied(exon[0] - 250, exon[1] + 230, exon[0] - 251, "before"), copied(exon[0] - 250, exon[1] + 230, exon[1] + 100, "inside"), copied(exon[0] + 20, exon[0] + 80, exon[0] + 19, "short")]
    _, found = annotate(S1=calls)
    result = found["S1"]
    effects = {name: result.best(name, "SOD1") for name in ("before", "inside", "short")}
    assert {name: {*effect["consequences"]} for name, effect in effects.items()} == {
        **dict.fromkeys(("before", "inside"), {"intron_variant", "feature_elongation", "coding_sequence_variant"}), "short": {"frameshift_variant", "feature_elongation", "coding_sequence_variant"}}
    assert effects["before"]["exon"] == "4/5" and result.summary["annotated"] == 3


def test_a_failure_names_no_variant_and_leaves_no_result(annotate):
    records = [record("chr21", 31_667_290 - SOD1, "A>C", name="D91A")]
    broken = gzip.compress(gzip.decompress((DATA / "genes.gff3.gz").read_bytes()).replace(b"\ttranscript\t", b"\tother\t"))
    for change, reason in (({"S1": files.callset(records, CONTIGS)[:-28]}, "integrated.vcf.gz is incomplete: it has no end marker"),
                           ({"S1": records, "given": {"genes.gff3.gz": broken}}, "genes.gff3.gz has no transcripts"),
                           ({"S1": records, "given": {"genome.fa": GENOME.replace(">chrM", ">chrN"), "genome.fa.fai": index(GENOME.replace(">chrM", ">chrN"))}}, "The genes are on contigs that the genome does not have: chrM")):
        run = annotate(wait=False, **change)
        with pytest.raises(AssertionError):
            run.wait()
        log = run.failure_logs()
        assert reason in log and "D91A" not in log and str(31_667_290 - SOD1) not in log, log
        assert not (run.results / "S1/vep.json").exists()


def test_other_users_cannot_read_which_variants_there_are(annotate):
    run, _ = annotate(S1=[record("chr21", 31_667_290 - SOD1, "A>C", name="secret")])
    assert files.open_to_others(run, "secret") == []


def test_a_genome_without_a_mitochondrial_one_is_annotated_if_the_genes_have_none_either(annotate):
    genome = GENOME[:GENOME.index(">chrM")]
    genes = gzip.compress(b"".join(line for line in gzip.decompress((DATA / "genes.gff3.gz").read_bytes()).splitlines(keepends=True) if not line.startswith(b"chrM")))
    contigs = {name: length for name, length in CONTIGS.items() if name != "chrM"}
    calls = files.callset([record("chr21", 31_667_290 - SOD1, "A>C", name="D91A")], contigs)
    _, found = annotate(given={"genome.fa": genome, "genome.fa.fai": index(genome), "genes.gff3.gz": genes}, S1=calls)
    assert found["S1"].best("D91A", "SOD1")["hgvsp"] == "p.(Asp91Ala)"


def test_a_genome_can_have_thousands_of_contigs_after_the_mitochondrial_one(annotate):
    """A program that stops reading at chrM would break the one that writes the names, and the job with it."""
    contigs = [f"chrUn_{number:06}v1_decoy" for number in range(2, 20_000)]
    fasta = GENOME + "".join(f">{name}\nACGT\n" for name in contigs)
    _, found = annotate(given={"genome.fa": fasta, "genome.fa.fai": index(fasta)}, S1=[record("chr21", 31_667_290 - SOD1, "A>C", name="D91A")])
    assert found["S1"].best("D91A", "SOD1")["hgvsp"] == "p.(Asp91Ala)"
