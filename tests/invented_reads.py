"""An invented mother, father, and child: their chromosomes, their reads, and what the integration would retain about each. Nothing here is real.

The mother has the copies m1 and m2, and the father f1 and f2. The child has `cm` from m1, and `cf` from f1. A variant names the copies that have it, so what a test expects comes from the inheritance alone.
On chrX, f1 is the only one of the father, and f2 the pseudoautosomal part of his chrY.

The example of gwflow-ont-inheritance has a small family from here. Write it again with

    PYTHONPATH=tests .env/bin/python tests/invented_reads.py "$(./dev image gwflow-ont-inheritance | tail -1)" "$(./dev image gwflow-ont-minimap2 | tail -1)" DIRECTORY
"""

import json
import random
import shutil
import sys
import tempfile
from pathlib import Path

from in_image import in_image
from invented_families import findings

source = random.Random("a family with reads")
CONTIGS = {"chr1": 60_000, "chr2": 40_000, "chrX": 40_000, "chrY": 20_000, "chrM": 16_000}
GENOME = {name: "".join(source.choices("ACGT", k=length)) for name, length in CONTIGS.items()}
GENOME["chr1"] = GENOME["chr1"][:20_100] + "C" + "A" * 12 + "G" + GENOME["chr1"][20_114:30_000] + "GATA" * 40 + GENOME["chr1"][30_160:]
REPEATS = "chr1\t30000\t30160\n"
SHARED = 10_000  # The pseudoautosomal region is the start of chrX and chrY.
PAR = f"chrX\t0\t{SHARED}\nchrY\t0\t{SHARED}\n"
BLOCK = 1000  # The phase block of every variant that has a phase
COPIES = {"child": ("cm", "cf"), "mother": ("m1", "m2"), "father": ("f1", "f2")}
FROM = {"m1": "cm", "f1": "cf"}
# The length of the reads, and their number on each copy. A new one starts every 400 bases. So 10 reads of each copy go across a small variant that is not within 20 bases of such a start.
LENGTH, DEPTH = 4000, 10


def other_base(base):
    return "CGTA"["ACGT".index(base)]


def turned(bases):
    return bases[::-1].translate(str.maketrans("ACGT", "TGCA"))


def fastq(name, reads, tags=""):
    """Every second read is of the other strand."""
    for index, read in enumerate(reads):
        if len(read) >= 1000:
            yield f"@{name}.{index}{tags}\n{turned(read) if index % 2 else read}\n+\n{'I' * len(read)}\n"


class Family:
    """Add variants, and then ask for the files of each person."""

    def __init__(self, sexes="XX", copies={}):
        self.sexes, self.numbers = {"child": sexes, "mother": "XX", "father": "XY"}, copies
        self.sites, self.said, self.lines, self.holes, self.unanswered, self.few, self.joined = {}, {}, [], [], [], [], []
        self.modules = {}  # The results of modules by person, as in findings.json

    def add(self, name, contig, position, on, deleted="", inserted="", /, **said):
        """A variant on some copies, such as "m1 cm", from this position. Without `deleted` and `inserted`, one base is another one. `said` changes the record of every person who has it."""
        start = position - 1
        if not deleted and not inserted:
            deleted, inserted = GENOME[contig][start], other_base(GENOME[contig][start])
        assert GENOME[contig].startswith(deleted, start)
        self.sites[name] = contig, start, deleted, inserted, {*on.split()}, said

    def passed_on(self, name, contig, position, on, /, *change, **said):
        """A variant of the parents. The child has it on the copies that it has from them."""
        self.add(name, contig, position, " ".join([on, *(FROM[copy] for copy in on.split() if copy in FROM)]), *change, **said)

    def say(self, person, name, **said):
        """What the callers say about a variant of one person, if it is not what the copies have. `call=None` means that they do not call it."""
        self.said[person, name] = said

    def show(self, person, name, reads):
        """A few reads of a person have a variant that no copy of this person has."""
        self.few.append((person, name, reads))

    def join(self, people, first, second):
        """Another chromosome of these people, made of two pieces (contig, start, end). A piece that starts at its end is turned around."""
        def bases(contig, start, end):
            return GENOME[contig][start:end] if start < end else turned(GENOME[contig][end:start])

        self.joined.append((people.split(), bases(*first) + bases(*second)))

    # The genomes

    def copies(self, person, contig):
        """The copies of a chromosome, each with the place where it ends."""
        first, second = COPIES[person]
        whole, sexes = CONTIGS[contig], self.sexes[person]
        if contig == "chrM":
            return {first: whole}
        if contig == "chrX" and sexes.count("X") < 2:
            return {first: whole, second: SHARED}
        if contig == "chrY":
            return {second if person == "child" else first: whole} if "Y" in sexes else {}
        return {first: whole, second: whole}

    def expected(self, person, contig, start):
        sexes = self.sexes[person]
        if contig == "chrM":
            return "many"
        if contig in ("chrX", "chrY"):
            return str(len(sexes) if start < SHARED else sexes.count(contig[-1]))
        return str(self.numbers.get(contig, 2) if person == "child" else 2)

    def sequence(self, contig, copy, end, more=()):
        """The bases of a copy. `more` has variants that it does not have itself."""
        parts, place = [], 0
        for name, (where, start, deleted, inserted, on, _) in sorted(self.sites.items(), key=lambda site: site[1][1]):
            if where == contig and start < end and (copy in on or name in more):
                parts += GENOME[contig][place:start], inserted
                place = start + len(deleted)
        return "".join([*parts, GENOME[contig][place:end]])

    def reads(self, person):
        """The FASTQ of a person. Each read has the tags HP and PS of its copy, if there are two."""
        step = LENGTH // DEPTH
        for contig in CONTIGS:
            copies = self.copies(person, contig)
            for number, (copy, end) in enumerate(copies.items(), 1):
                tags = f" HP:i:{number}\tPS:i:{BLOCK}" if len(copies) == 2 and end == CONTIGS[contig] else ""
                bases = self.sequence(contig, copy, end)
                pieces = [(start, bases[max(start, 0):start + LENGTH]) for start in range(step - LENGTH, len(bases), step)]
                for few, name, reads in self.few:
                    where, site, *_ = self.sites[name]
                    if few == person and where == contig and number == 1:
                        changed = self.sequence(contig, copy, end, more=[name])
                        across = [index for index, (start, _) in enumerate(pieces) if start + 500 < site < start + LENGTH - 500][:reads]
                        for index in across:
                            pieces[index] = pieces[index][0], changed[max(pieces[index][0], 0):pieces[index][0] + LENGTH]
                yield from fastq(f"{contig}.{copy}", (read for _, read in pieces), tags)
        for number, (people, bases) in enumerate(self.joined):
            if person in people:
                yield from fastq(f"joined.{number}", (bases[max(start, 0):start + LENGTH] for start in range(step - LENGTH, len(bases), step)))

    # What the integration says

    def record(self, person, name):
        contig, start, deleted, inserted, on, said = self.sites[name]
        said = said | self.said.get((person, name), {})
        copies = [copy for copy, end in self.copies(person, contig).items() if start < end]
        having = [int(copy in on) for copy in copies]
        if "call" in said and said["call"] is None or not any(having) and "call" not in said:
            return None
        expected = self.expected(person, contig, start)
        size = max(len(deleted), len(inserted))
        if len(having) == 2 and sum(having) == 1:
            zygosity, call = "heterozygous", f"{having[0]}|{having[1]}:40:{BLOCK}"
        elif expected == "many":
            zygosity, call = "mitochondrial", "./.:40:."
        else:
            zygosity, call = ("homozygous", "1/1:40:.") if len(having) == 2 else ("hemizygous", "1:40:.")
        info = {"CLASS": "structural" if size >= 50 else "small", "EXPECTED_COPIES": expected, "ZYGOSITY": zygosity}
        if size >= 50:
            info |= {"SVTYPE": "DEL", "END": start + size} if deleted else {"SVTYPE": "INS"}
            info["SVLEN"] = len(inserted) - len(deleted)
        info |= {key: value for key, value in said.items() if key.isupper()}
        if not (len(deleted) == len(inserted) == 1):  # Other changes need the base before them.
            start, deleted, inserted = start - 1, GENOME[contig][start - 1] + deleted, GENOME[contig][start - 1] + inserted
        return [contig, said.get("position", start + 1), said.get("id", name), *said.get("alleles", (deleted, inserted)), ".", said.get("tier", "PASS"),
                ";".join(f"{key}={value}" for key, value in info.items()), "GT:GQ:PS", said.get("call", call)]

    def files(self, person):
        """The files of a person as text, by name."""
        order = [*CONTIGS]
        lines = [record for name in self.sites if (record := self.record(person, name))] + [line for who, line in self.lines if who == person]
        lines.sort(key=lambda line: (order.index(line[0]), line[1]))
        header = ["##fileformat=VCFv4.2\n", '##FILTER=<ID=check,Description="A person has to look at it">\n', *(f"##contig=<ID={name},length={length}>\n" for name, length in CONTIGS.items()),
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"]
        places = []
        for contig, length in CONTIGS.items():
            start = 0
            for _, _, first, last in sorted(hole for hole in self.holes if hole[:2] == (person, contig)) + [(person, contig, length, length)]:
                places.append(f"{contig}\t{start}\t{first}\n")
                start = last
        numbers = {name: number for name, number in self.numbers.items() if person == "child"}
        return {"calls.vcf": "".join([*header, *("\t".join(map(str, line)) + "\n" for line in lines)]), "callable.bed": "".join(places),
                "unanswered.bed": "".join("\t".join(map(str, line)) + "\n" for who, *line in sorted(self.unanswered) if who == person), "findings.json": findings(self.sexes[person], numbers) | {"modules": self.modules.get(person, [])}}


def prepare(tools, aligner, directory, family, people=tuple(COPIES)):
    """Write the files of each person with the real minimap2, bgzip, and tabix, and return their paths by name."""
    (directory / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in GENOME.items()))
    given = {"repeats.bed": REPEATS, "par.bed": PAR}
    for person in people:
        (directory / person).mkdir(exist_ok=True)
        (directory / person / "reads.fastq").write_text("".join(family.reads(person)))
        for name, content in family.files(person).items():
            if name == "findings.json":
                given[f"{person}/{name}"] = content
            else:
                (directory / person / name).write_text(content)
    names = " ".join(people)
    in_image(aligner, directory, f"""samtools faidx genome.fa
for person in {names}; do
    minimap2 -a -x lr:hq -t 2 -y -Y --secondary=no -R '@RG\\tID:R1\\tSM:S1' genome.fa $person/reads.fastq 2> minimap2.log |
        samtools sort --no-PG --write-index -o $person/alignment.bam##idx##$person/alignment.bam.bai -
done""")
    in_image(tools, directory, f"""for person in {names}; do
    bgzip --force $person/calls.vcf $person/callable.bed $person/unanswered.bed
    tabix --force --preset vcf $person/calls.vcf.gz
    tabix --force --preset bed $person/callable.bed.gz
    tabix --force --preset bed $person/unanswered.bed.gz
done""")
    given |= {name: directory / name for name in ("genome.fa", "genome.fa.fai")}
    files = ("calls.vcf.gz", "calls.vcf.gz.tbi", "callable.bed.gz", "callable.bed.gz.tbi", "unanswered.bed.gz", "unanswered.bed.gz.tbi", "alignment.bam", "alignment.bam.bai")
    return given | {f"{person}/{name}": directory / person / name for person in people for name in files}


def joint_calls(tools, directory, people, *calls):
    """What Sniffles2 writes for a family. Each call has a name, the place, the type, the length, and for each person the genotype and the reads without and with it."""
    header = ["##fileformat=VCFv4.2", *(f"##contig=<ID={name},length={length}>" for name, length in CONTIGS.items()), "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *people])]
    lines = ["\t".join([contig, str(position), name, "N", f"<{kind}>", "60", "PASS", f"PRECISE;SVTYPE={kind};SVLEN={length};END={position + max(-length, 0)}", "GT:GQ:DR:DV:PS:ID",
                        *(f"{genotype}:60:{without}:{shows}:.:x" for genotype, without, shows in numbers)]) for name, contig, position, kind, length, *numbers in calls]
    (directory / "joint.vcf").write_text("\n".join([*header, *lines, ""]))
    in_image(tools, directory, "bgzip --force joint.vcf; tabix --force --preset vcf joint.vcf.gz")
    return {name: directory / name for name in ("joint.vcf.gz", "joint.vcf.gz.tbi")}


def write_example(tools, aligner, directory):
    """A boy with a variant from each parent, a new one on his chrX, one that a few reads of his mother show, and a deletion from his father."""
    lengths = {"chr2": 9000, "chrX": 15_000}
    bases = {name: GENOME[name][:length] for name, length in lengths.items()}
    for whole, part in ((CONTIGS, lengths), (GENOME, bases)):
        whole.clear()
        whole.update(part)
    family = Family("XY")
    family.passed_on("v1", "chr2", 2200, "m1")
    family.passed_on("v2", "chr2", 2600, "f1")
    family.passed_on("sv1", "chr2", 4001, "f1", GENOME["chr2"][4000:4300])
    family.add("v3", "chr2", 5800, "cm")
    family.show("mother", "v3", 3)
    family.add("v4", "chrX", 12_200, "cm")
    with tempfile.TemporaryDirectory() as work:
        files = prepare(tools, aligner, Path(work), family)
        files |= joint_calls(tools, Path(work), ("S1", "S2", "S3"), ("joint_1", "chr2", 4000, "DEL", -300, ("0/1", 9, 8), ("0/0", 18, 0), ("0/1", 9, 8)))
        files["repeats.bed"] = "chr2\t7000\t7040\n"
        for name, content in files.items():
            path = Path(directory, name)
            path.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(content, Path):
                shutil.copy(content, path)
            else:
                path.write_text(content if isinstance(content, str) else json.dumps(content, indent=2) + "\n")


if __name__ == "__main__":
    write_example(*sys.argv[1:])
