"""What the alignment Task makes of the filtered reads of one sample, with the real minimap2 and samtools."""

import subprocess
from pathlib import Path
from typing import NamedTuple

import pytest
import synthetic_reads as synthetic

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
GENOME = {name: "".join(lines) for name, *lines in (
    contig.split("\n") for contig in (EXAMPLE / "genome.fa").read_text().removeprefix(">").split("\n>"))}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(bases):
    return bases.translate(COMPLEMENT)[::-1]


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
def align(run_directory, runtime_image):
    """Align one uBAM file for each run, and return the header lines and the records. `files` replaces example files."""
    image = runtime_image("gwflow-ont-minimap2")

    def align(*runs, **files):
        _, settings = (EXAMPLE / "profile.toml").read_text().split("\n\n", 1)
        names = {f"R{number}": f"reads_{number}.bam" for number in range(1, len(runs) + 1)}
        table = "\n".join(["[runs]", *(f'{run} = "{name}"' for run, name in names.items())])
        files |= dict(zip(names.values(), runs)) | {"profile.toml": f"{table}\n\n{settings}"}
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        run.run()
        run.wait()
        samtools = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{run.results / 'align'}:/data", image,
                    "micromamba", "run", "-p", "/opt/conda/envs/runtime", "samtools"]
        view = subprocess.run([*samtools, "view", "--with-header", "--no-PG", "/data/alignment.bam"], text=True, check=True,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE).stdout.splitlines()
        header = [line for line in view if line.startswith("@")]
        return header, [Aligned.parse(line) for line in view[len(header):]]
    return align


def delivered(number, *sequences, **fields):
    """One run as the intake Task retains it: the read group line, the reads, and the file."""
    group = synthetic.read_group(synthetic.run_id(number), **fields)
    reads = synthetic.make_reads(number, len(sequences), group, sequences=sequences)
    return group, reads, synthetic.ubam(reads, group)


def test_the_runs_of_a_sample_become_one_sorted_alignment(align):
    _, first, first_file = delivered(1, GENOME["chr2"][50:500], GENOME["chr1"][300:800])
    _, second, second_file = delivered(2, GENOME["chr1"][100:600])
    header, records = align(first_file, second_file)
    assert header[0].startswith("@HD\t") and "\tSO:coordinate" in header[0]
    assert [(record.name, record.contig, record.position, record.cigar) for record in records] == [
        (second[0]["name"], "chr1", 100, "500M"), (first[1]["name"], "chr1", 300, "500M"), (first[0]["name"], "chr2", 50, "450M")]


def as_text(tags):
    """The tags of a delivered read as SAM writes them, without the read group."""
    integers = dict.fromkeys("CSI", "i")
    return {name: f"{integers.get(kind, kind)}:" + (",".join(map(str, ["C", *value])) if kind == "B" else str(value))
            for name, kind, value in tags if name != "RG"}


def test_every_record_keeps_the_tags_of_its_read(align):
    """MM counts bases from the start of the read as it was sequenced, also in a record on the reverse strand. MN is the
    length of the bases that MM describes, so a record with fewer bases would have invalid methylation tags."""
    forward, reverse = GENOME["chr1"][100:600], reverse_complement(GENOME["chr2"][50:500])
    split = GENOME["chr1"][250:600] + reverse_complement(GENOME["chr2"][100:400])
    unmapped, without_cpg = "ACGT" * 5, GENOME["chr1"][600:800].replace("CG", "CA")
    _, reads, file = delivered(1, forward, reverse, split, unmapped, without_cpg)
    _, records = align(file)
    flags = []
    for read in reads:
        own = [record for record in records if record.name == read["name"]]
        flags.append([record.flag for record in own])
        for record in own:
            assert (reverse_complement(record.bases) if record.flag & 16 else record.bases) == read["bases"]
            kept = as_text(read["tags"])
            assert {name: record.tags.get(name) for name in kept} == kept
            assert record.tags["MN"] == f"i:{len(record.bases)}"
    assert flags == [[0], [16], [0, 2064], [4], [0]]


def test_a_read_that_fits_in_two_places_has_one_record(align):
    """A second record would hold the methylation tags without the bases."""
    genome = (EXAMPLE / "genome.fa").read_text() + f">copy\n{GENOME['chr1']}\n"
    _, _, file = delivered(1, GENOME["chr1"][100:600])
    _, records = align(file, **{"genome.fa": genome})
    assert len(records) == 1


def fields(read_group):
    """The fields of an @RG line by name."""
    return dict(field.split(":", 1) for field in read_group.split("\t")[1:])


def test_each_run_has_one_read_group_that_names_the_sample(align):
    """Oxford Nanopore gives the sample ID as LB, and puts the barcode in SM or leaves SM out."""
    bases = GENOME["chr1"][100:600]
    first, _, first_file = delivered(1, bases, SM="barcode01")
    run = synthetic.run_id(2)
    second, later = synthetic.read_group(run), synthetic.read_group(run, ID=f"{run}_later")
    reads = [*synthetic.make_reads("second", 1, second, sequences=[bases]), *synthetic.make_reads("later", 1, later, sequences=[bases])]
    second_file = synthetic.ubam(reads, second, later)
    header, records = align(first_file, second_file)
    expected = [fields(group) | {"SM": "S1"} for group in (first, second)]
    assert [fields(line) for line in header if line.startswith("@RG")] == expected
    assert sorted(record.tags["RG"] for record in records) == sorted(f"Z:{expected[number]['ID']}" for number in (0, 1, 1))


def test_no_command_line_shows_more_of_a_read_group_than_its_id(align):
    """Every user of a compute node can read the arguments of its processes. LB holds the sample ID."""
    group, _, file = delivered(1, GENOME["chr1"][100:600], SM="barcode01")
    header, _ = align(file)
    commands = [line.partition("\tCL:")[2] for line in header if line.startswith("@PG")]
    assert any(command.startswith("minimap2 ") for command in commands)
    hidden = [value for name, value in fields(group).items() if name != "ID"]
    assert [value for value in hidden for command in commands if value in command] == []


def test_a_file_without_a_read_group_is_not_aligned(align):
    reads = [synthetic.without_tags(read, "RG") for read in delivered(1, GENOME["chr1"][100:600])[1]]
    with pytest.raises(AssertionError, match="reads.bam has no read group"):
        align(synthetic.ubam(reads))


def test_a_run_without_reads_keeps_its_read_group(align):
    """The quality filter can remove every read of a run."""
    for sequences, count in ([GENOME["chr1"][100:600]], 1), ([], 0):
        header, records = align(delivered(1, *sequences)[2], delivered(2)[2])
        assert len(records) == count
        assert len([line for line in header if line.startswith("@RG\t") and line.endswith("\tSM:S1")]) == 2
        assert [line.split("\t")[1] for line in header if line.startswith("@SQ")] == ["SN:chr1", "SN:chr2"]
