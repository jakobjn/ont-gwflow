"""What the Tasks make of a synthetic graph and synthetic reads, with the real vg, KMC, and samtools."""

import random
import re
import subprocess
import uuid
from pathlib import Path
from typing import NamedTuple

import pytest
import synthetic_graph as graph
import synthetic_reads as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
CONTIGS = [f"@SQ\tSN:{contig}\tLN:{len(bases)}" for contig, bases in graph.GENOME.items()]


def reverse_complement(bases):
    return bases.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class Aligned(NamedTuple):
    name: str
    flag: int
    contig: str
    position: int  # From 0
    cigar: str
    bases: str
    tags: dict

    @classmethod
    def parse(cls, line):
        name, flag, contig, position, _, cigar, _, _, _, bases, _, *tags = line.split("\t")
        return cls(name, int(flag), contig, int(position) - 1, cigar, bases, {tag[:2]: tag[3:] for tag in tags})


@pytest.fixture
def example(run_directory, runtime_image):
    image = runtime_image("gwflow-ont-vg-giraffe")
    return lambda env={}, **files: run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image} | env)


@pytest.fixture
def alignment(runtime_image):
    """Read the header lines and the records of the alignment that a run directory retains."""
    def read(run):
        samtools = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{run.results / 'map'}:/data",
                    runtime_image("gwflow-ont-vg-giraffe"), "micromamba", "run", "-p", "/opt/conda/envs/runtime", "samtools"]
        view = subprocess.run([*samtools, "view", "--with-header", "--no-PG", "/data/alignment.bam"], text=True, check=True,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE).stdout.splitlines()
        header = [line for line in view if line.startswith("@")]
        return header, [Aligned.parse(line) for line in view[len(header):]]
    return read


@pytest.fixture
def align(example, alignment):
    """Align the uBAM files of the runs R1 and R2, and return the header lines and the records."""
    def align(first, second):
        run = example(**{"reads_1.bam": first, "reads_2.bam": second})
        run.run()
        run.wait()
        assert (run.results / "map/alignment.bam.bai").read_bytes()[:4] == b"BAI\1"
        return alignment(run)
    return align


def filtered(number, *sequences, **fields):
    """One run as the intake Task retains it: the read group line, the reads, and the file."""
    group = synthetic.read_group(synthetic.run_id(number), **fields)
    reads = synthetic.make_reads(number, len(sequences), group, sequences=sequences)
    return group, reads, synthetic.ubam(reads, group)


def fields(read_group):
    """The fields of an @RG line by name."""
    return dict(field.split(":", 1) for field in read_group.split("\t")[1:])


def as_text(tags):
    """The tags of a read as SAM writes them."""
    integers = dict.fromkeys("CSI", "i")
    return {name: f"{integers.get(kind, kind)}:" + (",".join(map(str, ["C", *value])) if kind == "B" else str(value))
            for name, kind, value in tags}


@pytest.mark.parametrize("lines, problem", [
    (graph.fasta_index().replace("chr2", "2"), "GRCh38#0#chr2 "),
    (graph.fasta_index().replace("chr1\t24000", "chr1\t23999"), "GRCh38#0#chr1 "),
], ids=["other names", "other lengths"])
def test_a_graph_of_another_reference_is_refused(example, lines, problem):
    run = example(**{"genome.fa.fai": lines})
    run.run("index__example")
    with pytest.raises(AssertionError, match=problem):
        run.wait("index__example")
    assert not (run.results / "index").exists()


def test_reads_go_through_the_graph_to_their_positions_on_grch38_with_their_tags(align):
    """MM counts bases from the start of the read as it was sequenced, also in a record on the reverse strand. MN is the
    length of the bases that MM describes, so a record with fewer bases would have invalid methylation tags."""
    insertion, deletion = (graph.haplotype("A", 1, contig, position - 1700, position + 1300)
                           for contig, position, *_ in (graph.INSERTION, graph.DELETION))
    unknown = "".join(random.Random("unknown").choices("ACGT", k=3000))
    without_cpg = graph.GENOME["chr2"][7000:10000].replace("CG", "CA")
    first_group, first, first_file = filtered(1, insertion, reverse_complement(deletion), unknown, without_cpg)
    second_group, second, second_file = filtered(2, reverse_complement(graph.GENOME["chr2"][1000:4000]), SM="barcode01")
    header, records = align(first_file, second_file)

    groups = [f"{first_group}\tSM:S1", second_group.replace("\tSM:barcode01", "") + "\tSM:S1"]
    assert [line for line in header if line.startswith("@SQ")] == CONTIGS
    assert [line for line in header if line.startswith("@RG")] == groups
    assert "\tSO:coordinate" in header[0]

    reads = [*first, *second]
    assert [(reads[[read["name"] for read in reads].index(record.name)]["bases"], record.flag, record.contig, record.position)
            for record in records] == [
        (insertion, 0, "chr1", graph.INSERTION[1] - 1700), (reverse_complement(deletion), 16, "chr1", graph.DELETION[1] - 1700),
        (second[0]["bases"], 16, "chr2", 1000), (without_cpg, 0, "chr2", 7000), (unknown, 4, "*", -1)]
    assert "300I" in re.findall(r"\d+I", records[0].cigar) and "200D" in re.findall(r"\d+D", records[1].cigar)
    for record in records:
        read = next(read for read in reads if read["name"] == record.name)
        assert (reverse_complement(record.bases) if record.flag & 16 else record.bases) == read["bases"]
        delivered = as_text(read["tags"])
        assert {name: record.tags.get(name) for name in delivered} == delivered
        assert record.tags["MN"] == f"i:{len(record.bases)}"


def test_a_file_that_was_cut_off_is_refused(example):
    """Samtools can wait forever for the rest of such a file."""
    whole = (EXAMPLE / "reads_1.bam").read_bytes()
    run = example(**{"reads_1.bam": whole[:len(whole) // 2]})
    run.run()
    with pytest.raises(AssertionError, match="was missing EOF block"):
        run.wait()


def test_runs_without_reads_give_an_empty_alignment(align):
    empty = [filtered(number) for number in (1, 2)]
    header, records = align(*(file for _, _, file in empty))
    assert [line for line in header if line.startswith("@SQ")] == CONTIGS
    assert [line for line in header if line.startswith("@RG")] == [f"{group}\tSM:S1" for group, _, _ in empty]
    assert records == []


def test_one_run_may_be_empty_and_few_reads_are_enough(align):
    _, reads, file = filtered(2, graph.GENOME["chr2"][1000:4000])
    header, (record,) = align(filtered(1)[2], file)
    assert (record.name, record.contig, record.position, record.cigar) == (reads[0]["name"], "chr2", 1000, "3000M")
    assert len([line for line in header if line.startswith("@RG")]) == 2


def test_a_read_that_fits_in_two_places_has_one_record(align):
    """No arm writes secondary alignments."""
    start, _ = graph.REPEAT
    _, records = align(filtered(1, graph.GENOME["chr1"][start + 200:start + 3200])[2], filtered(2)[2])
    assert [(record.flag, record.cigar) for record in records] == [(0, "3000M")]


def test_each_run_has_one_read_group_that_names_the_sample(align):
    """Oxford Nanopore gives the sample ID as LB, and puts the barcode in SM or leaves SM out."""
    bases = graph.GENOME["chr2"][1000:4000]
    first, _, first_file = filtered(1, bases, SM="barcode01")
    run = synthetic.run_id(2)
    second, later = synthetic.read_group(run), synthetic.read_group(run, ID=f"{run}_later")
    reads = [*synthetic.make_reads("second", 1, second, sequences=[bases]), *synthetic.make_reads("later", 1, later, sequences=[bases])]
    header, records = align(first_file, synthetic.ubam(reads, second, later))
    expected = [fields(group) | {"SM": "S1"} for group in (first, second)]
    assert [fields(line) for line in header if line.startswith("@RG")] == expected
    assert sorted(record.tags["RG"] for record in records) == sorted(f"Z:{expected[number]['ID']}" for number in (0, 1, 1))


def test_no_command_line_shows_more_of_a_read_group_than_its_id(example, alignment):
    """Every user of a compute node can read the arguments of its processes, and LB holds the sample ID. Bash writes each command
    of the jobs to their logs, with its arguments as the process gets them."""
    marker = uuid.uuid4().hex
    hidden = {name: f"{name}-{marker}" for name in ("LB", "SM", "PU", "PM", "DS")}
    run = example({"APPTAINERENV_SHELLOPTS": "xtrace"}, **{
        "reads_1.bam": filtered(1, graph.GENOME["chr2"][1000:4000], **hidden)[2], "reads_2.bam": filtered(2)[2]})
    run.run()
    run.wait()
    group, _ = (fields(line) for line in alignment(run)[0] if line.startswith("@RG"))
    assert {name: group[name] for name in hidden} == hidden | {"SM": "S1"}
    log = "".join(run.gwflow("logs", "--stderr", "--no-pager", job).stdout for job in run.submissions())
    for command in ("kmc -k29 ", "vg haplotypes ", "vg giraffe ", "samtools fastq ", "awk -v id=", "samtools sort "):
        assert f"+ {command}" in log
    assert [line for line in log.splitlines() if marker in line] == []
