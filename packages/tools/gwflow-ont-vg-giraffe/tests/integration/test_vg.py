"""What the Tasks make of a synthetic graph and synthetic reads, with the real vg, KMC, and samtools."""

import random
import re
import subprocess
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
    return lambda **files: run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})


@pytest.fixture
def align(example, runtime_image):
    """Align the uBAM files of the runs R1 and R2, and return the header lines and the records."""
    def align(first, second):
        run = example(**{"reads_1.bam": first, "reads_2.bam": second})
        run.run()
        run.wait()
        assert (run.results / "map/alignment.bam.bai").read_bytes()[:4] == b"BAI\1"
        samtools = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{run.results / 'map'}:/data",
                    runtime_image("gwflow-ont-vg-giraffe"), "micromamba", "run", "-p", "/opt/conda/envs/runtime", "samtools"]
        view = subprocess.run([*samtools, "view", "--with-header", "--no-PG", "/data/alignment.bam"], text=True, check=True,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE).stdout.splitlines()
        header = [line for line in view if line.startswith("@")]
        return header, [Aligned.parse(line) for line in view[len(header):]]
    return align


def filtered(number, *sequences, **fields):
    """One run as the intake Task retains it: the read group line, the reads, and the file."""
    group = synthetic.read_group(synthetic.run_id(number), **fields)
    reads = synthetic.make_reads(number, len(sequences), group, sequences=sequences)
    return group, reads, synthetic.ubam(reads, group)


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
