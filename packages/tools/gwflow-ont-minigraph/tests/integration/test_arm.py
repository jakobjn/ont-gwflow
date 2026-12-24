"""What the Tasks make of the filtered reads of one sample, with the real minigraph, vg, and samtools.

The example graph has these segments. Every expected position below is counted from them by hand.

    chr1  s1 0-3000, s2 3000-6000, s3 6000-6400, s4 6400-12000
    chr2  s5 0-5000
    s6    600 bases that a haplotype has between s1 and s2. The haplotype also goes from s2 to s4, without s3.
"""

import gzip
import json
import re
import subprocess
from pathlib import Path
from typing import NamedTuple

import pytest
import synthetic_reads as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
SEGMENT = {fields[1]: fields[2] for line in (EXAMPLE / "graph.gfa").read_text().splitlines()
           if (fields := line.split("\t"))[0] == "S"}
CHR1, CHR2, INSERTION = "".join(SEGMENT[name] for name in ("s1", "s2", "s3", "s4")), SEGMENT["s5"], SEGMENT["s6"]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(bases):
    return bases.translate(COMPLEMENT)[::-1]


def delivered(number, *sequences, **fields):
    """One run as the intake Task retains it: the read group line, the reads, and the file."""
    group = synthetic.read_group(synthetic.run_id(number), **fields)
    reads = synthetic.make_reads(number, len(sequences), group, sequences=sequences)
    return group, reads, synthetic.ubam(reads, group)


@pytest.fixture
def arm(run_directory, runtime_image):
    """Run the example, or one Task of it, on the uBAM files of the runs R1 and R2. `files` replaces other files of the example."""
    image = runtime_image("gwflow-ont-minigraph")

    def arm(first, second=delivered(2)[2], tasks=(), env=None, **files):
        run = run_directory(EXAMPLE, files={"reads_1.bam": first, "reads_2.bam": second} | files,
                            env={"WORKFLOW_SIF": image} | (env or {}))
        run.run(*tasks)
        run.wait(*tasks)
        return run
    return arm


def test_the_graph_alignment_is_retained(arm):
    haplotype = CHR1[2000:3000] + INSERTION + CHR1[3000:4000]
    _, reads, file = delivered(1, CHR1[500:2500], haplotype, reverse_complement(haplotype), CHR1[5000:6000] + CHR1[6400:7400])
    results = arm(file, delivered(2, CHR2[1000:3000])[2]).results / "align"
    records = [line.split("\t") for line in gzip.decompress((results / "graph.gaf.gz").read_bytes()).decode().splitlines()]
    # minigraph leaves out a few bases at the ends of a read, so compare where the first base of the read would be.
    found = [(path, int(path_start) - int(start)) for _, _, start, _, _, path, _, path_start, *_ in records]
    assert found == [(">s1", 500), (">s1>s6>s2", 2000), ("<s2<s6<s1", 2000), (">s2>s4", 2000), (">s5", 1000)]
    assert [record[0] for record in records][:4] == [read["name"] for read in reads]


def test_the_metrics_describe_how_the_reads_align_to_the_graph(arm):
    split = CHR1[7000:9000] + CHR2[1000:2500]
    unrelated = "".join(synthetic.make_reads("unrelated", 1, "@RG\tID:x", lengths=[1500])[0]["bases"])
    results = arm(delivered(1, CHR1[500:2500], split, unrelated)[2], delivered(2, INSERTION)[2]).results / "align"
    metrics = json.loads((results / "metrics.json").read_text())
    # The reads have no errors, so every aligned base is a match. An alignment starts and ends with a minimizer (k = 17,
    # w = 11), so each of the 8 ends can lack 27 bases.
    aligned = metrics.pop("aligned_bases")
    assert 6100 - 8 * 27 <= aligned <= 6100
    assert metrics == {
        "schema_version": 1, "reads": 4, "bases": 7600, "aligned_reads": 3, "split_reads": 1,
        "matches": aligned, "alignment_columns": aligned,
        "by_mapping_quality": [{"from": 60, "reads": 3, "bases": 6100}],
    }
    names = [line.split(b"\t")[0] for line in gzip.decompress((results / "graph.gaf.gz").read_bytes()).splitlines()]
    assert len(names) == 4 and len(set(names)) == 3, "The GAF leaves out reads that do not align"


class Aligned(NamedTuple):
    name: str
    flag: int
    contig: str
    position: int  # From 0
    cigar: str
    bases: str
    qualities: str
    tags: dict

    @classmethod
    def parse(cls, line):
        name, flag, contig, position, _, cigar, _, _, _, bases, qualities, *tags = line.split("\t")
        return cls(name, int(flag), contig, int(position) - 1, cigar, bases, qualities, {tag[:2]: tag[3:] for tag in tags})


@pytest.fixture
def view(runtime_image):
    """The header lines and the records of the projected alignment."""
    def view(results):
        samtools = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{results / 'project'}:/data",
                    runtime_image("gwflow-ont-minigraph"), "micromamba", "run", "-p", "/opt/conda/envs/runtime", "samtools"]
        lines = subprocess.run([*samtools, "view", "--with-header", "--no-PG", "/data/alignment.bam"], text=True, check=True,
                               stdin=subprocess.DEVNULL, stdout=subprocess.PIPE).stdout.splitlines()
        header = [line for line in lines if line.startswith("@")]
        return header, [Aligned.parse(line) for line in lines[len(header):]]
    return view


# Reads without errors, and where each must be on GRCh38: flag, contig, position from 0, and CIGAR string of every record.
PLACED = {
    "forward": (CHR1[500:2500], [(0, "chr1", 500, "2000M")]),
    "reverse": (reverse_complement(CHR2[1000:3000]), [(16, "chr2", 1000, "2000M")]),
    "through the insertion": (CHR1[2000:3000] + INSERTION + CHR1[3000:4000], [(0, "chr1", 2000, "1000M600I1000M")]),
    "through the insertion, reverse": (reverse_complement(CHR1[2000:3000] + INSERTION + CHR1[3000:4000]),
                                       [(16, "chr1", 2000, "1000M600I1000M")]),
    "across the deletion": (CHR1[5000:6000] + CHR1[6400:7400], [(0, "chr1", 5000, "1000M400D1000M")]),
    "reference allele of both": (CHR1[2500:6900], [(0, "chr1", 2500, "4400M")]),
    "ends in the insertion": (CHR1[2000:3000] + INSERTION[:500], [(0, "chr1", 2000, "1000M500S")]),
    # The insertion ends in the same two bases as the reference before it.
    "starts in the insertion": (INSERTION[100:] + CHR1[3000:4000], [(0, "chr1", 2998, "498S1002M")]),
    "only in the insertion": (INSERTION, [(4, "*", -1, "*")]),
    "an insertion that the graph lacks": (CHR2[500:1500] + CHR1[9000:9300] + CHR2[1500:2500], [(0, "chr2", 500, "1000M300I1000M")]),
    "two contigs": (CHR1[7000:9000] + CHR2[1000:2500], [(0, "chr1", 7000, "2000M1500S"), (2048, "chr2", 1000, "2000S1500M")]),
    "two contigs and strands": (CHR1[7000:9000] + reverse_complement(CHR2[1000:2500]),
                                [(0, "chr1", 7000, "2000M1500S"), (2064, "chr2", 1000, "1500M2000S")]),
    "unrelated": (synthetic.make_reads("unrelated", 1, "@RG\tID:x", lengths=[1500])[0]["bases"], [(4, "*", -1, "*")]),
}


def aligned_bases(position, cigar):
    """The position on the reference of each aligned base of a read."""
    bases, base = {}, 0
    for length, operation in re.findall(r"(\d+)([MIDS])", cigar):
        if operation == "M":
            bases |= {base + step: position + step for step in range(int(length))}
        base += int(length) * (operation in "MIS")
        position += int(length) * (operation in "MD")
    return bases


def test_the_projection_gives_the_known_positions_on_grch38(arm, view):
    _, reads, file = delivered(1, *(bases for bases, _ in PLACED.values()))
    _, records = view(arm(file).results)
    for read, (case, (_, expected)) in zip(reads, PLACED.items()):
        found = sorted(record for record in records if record.name == read["name"])
        assert [(record.flag, record.contig) for record in found] == [(flag, contig) for flag, contig, _, _ in expected], case
        for record, (*_, position, cigar) in zip(found, expected):
            right, bases = aligned_bases(position, cigar), aligned_bases(record.position, record.cigar)
            assert bases.items() <= right.items(), f"{case}: {record.position} {record.cigar}"
            # minigraph aligns from the first to the last minimizer, so an end of an alignment can lack 27 bases (see above).
            missing = sorted(right.keys() - bases.keys())
            ends = [base for base in missing if base < min(right) + 27 or base > max(right) - 27]
            assert missing == ends, f"{case}: {record.position} {record.cigar}"
    places = [("chr1", "chr2", "*").index(record.contig) * 100_000 + record.position for record in records]
    assert places == sorted(places)


def as_text(tags):
    """The tags of a delivered read as SAM writes them, without the read group."""
    integers = dict.fromkeys("CSI", "i")
    return {name: f"{integers.get(kind, kind)}:" + (",".join(map(str, ["C", *value])) if kind == "B" else str(value))
            for name, kind, value in tags if name != "RG"}


def test_every_record_keeps_the_bases_and_the_tags_of_its_read(arm, view):
    """MM counts bases from the start of the read as it was sequenced, also in a record on the reverse strand. MN is the
    length of the bases that MM describes, so a record with fewer bases would have invalid methylation tags."""
    split = CHR1[7000:9000] + reverse_complement(CHR2[1000:2500])
    group, reads, _ = delivered(1, CHR1[500:2500], reverse_complement(CHR2[1000:3000]), split, INSERTION, "ACGT" * 5,
                                CHR1[9000:10000].replace("CG", "CA"), CHR1[500:2500])
    # fn names the POD5 file of a read, and vg takes it for the other read of a pair. xx has the characters that the arm escapes.
    reads = [read | {"tags": [*read["tags"], ("fn", "Z", "PAA12345.pod5"), ("xx", "Z", "100%09 %25;,")]} for read in reads]
    reads[-1] = synthetic.without_tags(reads[-1], *(tag for tag, _, _ in reads[-1]["tags"]))
    _, records = view(arm(synthetic.ubam(reads, group)).results)
    flags = []
    for read in reads:
        own = [record for record in records if record.name == read["name"]]
        flags.append([record.flag for record in own])
        for record in own:
            reverse = record.flag & 16
            assert (reverse_complement(record.bases) if reverse else record.bases) == read["bases"]
            assert [ord(quality) - 33 for quality in record.qualities[::-1 if reverse else 1]] == read["qualities"]
            kept = as_text(read["tags"])
            assert {name: record.tags.get(name) for name in kept} == kept
            assert record.tags.get("MN", f"i:{len(record.bases)}") == f"i:{len(record.bases)}"
    assert flags == [[0], [16], [0, 2064], [4], [4], [0], [0]]


def test_a_read_that_fits_in_two_places_has_one_record(arm, view):
    """A secondary record would hold the methylation tags without the bases."""
    graph = (EXAMPLE / "graph.gfa").read_text() + f"S\ts7\t{CHR2}\tLN:i:5000\tSN:Z:GRCh38#0#copy\tSO:i:0\tSR:i:0\n"
    contigs = (EXAMPLE / "genome.fa.fai").read_text() + "copy\t5000\t18326\t60\t61\n"
    run = arm(delivered(1, CHR2[1000:3000])[2], **{"graph.gfa": graph, "genome.fa.fai": contigs})
    _, records = view(run.results)
    assert [record.flag & ~16 for record in records] == [0]
    assert json.loads((run.results / "align/metrics.json").read_text())["split_reads"] == 0


def fields(line):
    """The fields of a header line by name."""
    return dict(field.split(":", 1) for field in line.split("\t")[1:])


def test_the_header_has_the_contigs_of_the_reference_and_one_read_group_for_each_run(arm, view):
    """Oxford Nanopore gives the sample ID as LB, and puts the barcode in SM or leaves SM out."""
    first, _, first_file = delivered(1, CHR1[500:2500], SM="barcode01")
    run = synthetic.run_id(2)
    second, later = synthetic.read_group(run), synthetic.read_group(run, ID=f"{run}_later")
    reads = [*synthetic.make_reads("second", 1, second, sequences=[CHR2[:2000]]),
             *synthetic.make_reads("later", 1, later, sequences=[INSERTION])]
    header, records = view(arm(first_file, synthetic.ubam(reads, second, later)).results)
    assert header[0].startswith("@HD\t") and "\tSO:coordinate" in header[0]
    assert [line for line in header if line.startswith("@SQ")] == [
        "@SQ\tSN:chr1\tLN:12000", "@SQ\tSN:chr2\tLN:5000", "@SQ\tSN:decoy\tLN:1000"]
    expected = [fields(group) | {"SM": "S1"} for group in (first, second)]
    assert [fields(line) for line in header if line.startswith("@RG")] == expected
    assert [record.tags["RG"] for record in records] == [f"Z:{expected[number]['ID']}" for number in (0, 1, 1)]


def test_no_command_has_the_sample_id_of_the_laboratory(arm, view):
    """Every user of a shared node can read the arguments of a process. Bash prints those of each command that it starts."""
    private = {"LB": "LAB-SECRET", "SM": "barcode-secret", "PU": "FLOWCELL-SECRET", "DS": "runid=secret basecall_model=secret"}
    run = arm(delivered(1, CHR1[500:2500], **private)[2], env={"APPTAINERENV_SHELLOPTS": "xtrace"})
    header, _ = view(run.results)
    assert any("\tLB:LAB-SECRET" in line for line in header), "The header still has what the laboratory delivered"
    for job, command in {"align__S1.A2__align": "minigraph -c", "project__S1.A2__project": "vg surject"}.items():
        commands = run.gwflow("logs", "--stderr", "--no-pager", job).stdout
        assert f"+ {command}" in commands, "Bash printed the commands"
        assert "secret" not in commands.lower()


@pytest.mark.parametrize("sequences", [[CHR1[500:2500]], []])
def test_a_run_without_reads_is_valid(arm, view, sequences):
    """The quality filter can remove every read of a run, and of a sample."""
    results = arm(delivered(1, *sequences)[2], delivered(2)[2]).results
    header, records = view(results)
    assert len(records) == len(sequences)
    assert len([line for line in header if line.startswith("@RG\t") and line.endswith("\tSM:S1")]) == 2
    assert [fields(line)["SN"] for line in header if line.startswith("@SQ")] == ["chr1", "chr2", "decoy"]
    assert json.loads((results / "align/metrics.json").read_text())["reads"] == len(sequences)
    assert json.loads((results / "project/projection.json").read_text())["reads"] == len(sequences)


def test_the_projection_reports_what_became_of_the_reads(arm):
    """A read inside inserted sequence aligns to the graph, but has no place on GRCh38."""
    split = CHR1[7000:9000] + CHR2[1000:2500]
    results = arm(delivered(1, CHR1[500:2500], INSERTION, split, "ACGT" * 5)[2]).results
    assert json.loads((results / "project/projection.json").read_text()) == {
        "schema_version": 1, "reads": 4, "aligned_to_graph": 3, "projected": 2, "supplementary_alignments": 1}


FAI = (EXAMPLE / "genome.fa.fai").read_text()
GFA = (EXAMPLE / "graph.gfa").read_text()
WORKFLOW = (EXAMPLE / "workflow.py").read_text()
OTHER_ORDER = WORKFLOW.replace("""    gaf_projection(
        reads=reads,""", """    gaf_projection(
        reads=SampleReads("S1", {"R2": "reads_2.bam", "R1": "reads_1.bam"}),""")


BEFORE, _, AFTER = WORKFLOW.rpartition('fai="genome.fa.fai"')
OTHER_REFERENCE = f'{BEFORE}fai="other.fai"{AFTER}'


@pytest.mark.parametrize("task, files, message", [
    ("index__tiny", {"genome.fa.fai": FAI.replace("chr2\t5000", "chr2\t5001")},
     "chr2 has 5000 bases up to position 5000 in the graph, and 5001 in"),
    ("index__tiny", {"genome.fa.fai": FAI.replace("chr2", "2")},
     "chr2 has 5000 bases up to position 5000 in the graph, and no entry in"),
    ("index__tiny", {"profile.toml": (EXAMPLE / "profile.toml").read_text().replace("GRCh38#0#", "GRCh38.")},
     "GRCh38#0#chr1 has 12000 bases"),
    ("index__tiny", {"graph.gfa": GFA.replace("SO:i:6400", "SO:i:6500")},
     "chr1 has 12000 bases up to position 12100 in the graph"),
    ("index__tiny", {"graph.gfa": GFA.replace("SR:i:0", "SR:i:1")}, "the graph has none"),
    ("index__tiny", {"graph.gfa": GFA.replace("\tSR:i:0\n", "\n", 1)}, "Segment s1 has no SN, SO, and SR"),
    ("index__tiny", {"graph.gfa": GFA.replace("\t0M\t", "\t5M\t", 1)}, "The segments s1 and s2 overlap"),
    ("project__S1.A2", {"workflow.py": OTHER_REFERENCE, "other.fai": FAI.replace("chr2\t5000", "chr2\t5001")},
     "The reference has no contig chr2 of 5000 bases, but the graph does"),
    ("project__S1.A2", {"workflow.py": OTHER_ORDER}, "The GAF was made from other reads, or in another order"),
    ("project__S1.A2", {"reads_2.bam": delivered(1, CHR2[:2000])[2]}, "R2 has the same read group as another run"),
    ("project__S1.A2", {"reads_2.bam": synthetic.ubam(delivered(2, CHR2[:2000])[1])}, "R2 has no read group"),
])
def test_files_that_do_not_belong_together_are_refused(arm, task, files, message):
    with pytest.raises(AssertionError, match=re.escape(message)):
        arm(delivered(1, CHR1[500:2500])[2], tasks=[task], **{"reads_2.bam": delivered(2, CHR2[:2000])[2]} | files)


def test_a_compressed_graph_gives_the_same_index(arm):
    first, second = (arm(delivered(1)[2], tasks=["index__tiny"], **{"graph.gfa": graph}).results / "index"
                     for graph in (GFA, gzip.compress(GFA.encode())))
    for name in ("graph.segments.tsv", "graph.contigs.tsv"):
        assert (first / name).read_text() == (second / name).read_text()
    assert (first / "graph.contigs.tsv").read_text() == "chr1\t12000\nchr2\t5000\n"
