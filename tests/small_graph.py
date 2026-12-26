"""Make a small pangenome graph of the invented genome of small_callsets.py, and the alignment of a man whose variants are known.

A variant is what the functions of small_callsets.py return: the contig, the position from 1, the reference bases, and the alternative bases.

Write the graph and the alignment that belong to the constructed callsets of small_callsets.py as an example again with

    PYTHONPATH=tests python3 tests/small_graph.py IMAGE DIRECTORY...
"""

import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from in_image import in_image, sam
from small_callsets import GENOME, snv

REVERSED = str.maketrans("ACGT", "TGCA")
READ_LENGTH = 5000
# What the man of the constructed callsets has where they do not agree. DeepVariant missed a copy at 2000, and longcallD is wrong at 1500. The graph
# knows all of it, but not chr2.
KNOWN = [snv(1000), snv(1500), snv(2000), snv(2040)]
COPIES = {"chr1": [[snv(1000), snv(2000), snv(2040)], [snv(2000)]]}


def changed(contig, variants):
    """The sequence of a contig with variants in it, which do not overlap."""
    bases, done = "", 0
    for name, position, ref, alt in sorted(variants, key=lambda variant: variant[1]):
        if name == contig:
            assert GENOME[contig][position - 1:position - 1 + len(ref)] == ref and position > done
            bases += GENOME[contig][done:position - 1] + alt
            done = position - 1 + len(ref)
    return bases + GENOME[contig][done:]


def gfa(variants, contigs=("chr1", "chrX", "chrY")):
    """The graph in GFA 1.1, with a walk for the reference and for each haplotype.

    The names have the form of the graphs of the HPRC: CHM13 is a second reference with the same names of contigs, and those of the haplotypes are
    accessions. Here CHM13 is like GRCh38, and has a chr2 of its own that is not joined to anything of GRCh38.

    The first haplotype has every variant that does not overlap another one, and the next ones have the rest. After them comes one haplotype for each
    variant alone, because vg prefers a wrong base to a combination of two near variants that no haplotype has.
    """
    segments, links, walks = [], set(), []

    def segment(bases):
        segments.append(bases)
        return len(segments)

    for contig in contigs:
        haplotypes = [[]]
        for _, position, ref, alt in sorted({variant for variant in variants if variant[0] == contig}, key=lambda variant: variant[1]):
            # Without the base that a VCF file writes before an insertion or a deletion
            same = 1 if ref[0] == alt[0] else 0
            start, end = position - 1 + same, position - 1 + len(ref)
            free = next((haplotype for haplotype in haplotypes if not haplotype or haplotype[-1][1] < start), None)
            if free is None:
                haplotypes.append(free := [])
            free.append((start, end, alt[same:] and segment(alt[same:])))
        haplotypes += [[variant] for haplotype in haplotypes for variant in haplotype if len(haplotype) > 1]
        cuts = sorted({0, len(GENOME[contig]), *(cut for haplotype in haplotypes for variant in haplotype for cut in variant[:2])})
        shared = [(start, end, segment(GENOME[contig][start:end])) for start, end in zip(cuts, cuts[1:])]
        for number, haplotype in enumerate([[], *haplotypes]):
            kept = [piece for piece in shared if not any(start <= piece[0] < end for start, end, _ in haplotype)]
            # An insertion comes before the piece of the reference that starts at the same place.
            walk = [name for _, _, name in sorted([*kept, *((start, start, name) for start, _, name in haplotype if name)])]
            links |= set(zip(walk, walk[1:]))
            length = sum(len(segments[step - 1]) for step in walk)
            names = [f"HG{number:05}\t1\tCM{len(walks):06}.1"] if number else [f"{sample}\t0\t{contig}" for sample in ("GRCh38", "CHM13")]
            walks += [f"W\t{name}\t0\t{length}\t" + "".join(f">{step}" for step in walk) for name in names]
    if "chr2" not in contigs:
        walks.append(f"W\tCHM13\t0\tchr2\t0\t{len(GENOME['chr2'])}\t>{segment(GENOME['chr2'])}")
    return "\n".join(["H\tVN:Z:1.1\tRS:Z:CHM13 GRCh38", *(f"S\t{name}\t{bases}" for name, bases in enumerate(segments, 1)),
                      *(f"L\t{first}\t+\t{second}\t+\t0M" for first, second in sorted(links)), *walks, ""])


def noisy(bases, source):
    """The bases with the mistakes of a nanopore read. In a run of one base, a base is often missing."""
    read, number = [], 0
    while number < len(bases):
        run = 1
        while number + run < len(bases) and bases[number + run] == bases[number]:
            run += 1
        kept = run - (run > 3 and source.random() < 0.03 * run)
        for _ in range(kept):
            chance = source.random()
            if chance < 0.004:
                read.append(source.choice("ACGT"))
            elif chance > 0.008:
                read.append(bases[number])
            if chance > 0.996:
                read.append(source.choice("ACGT"))
        number += run
    return "".join(read)


def alignments(copies, depth=16, seed="reads", until=None):
    """The records of a BAM file with reads from both copies of each contig, or from its first bases. `copies` has the variants of each copy, by contig.

    The place of a read is that on the changed contig, so it is a little wrong behind a long insertion or deletion.
    """
    source, records = random.Random(seed), []
    for contig, haplotypes in copies.items():
        for variants in haplotypes:
            bases = changed(contig, variants)[:until]
            step = READ_LENGTH // depth
            for start in range(source.randrange(step) - READ_LENGTH, len(bases), step):
                read = noisy(bases[max(start, 0):start + READ_LENGTH], source)
                position = min(max(start, 0) + 1, len(GENOME[contig]) - len(read) + 1)
                if len(read) < 500 or position < 1:
                    continue
                flag = source.choice([0, 16])
                records.append((f"read{len(records)}", flag, contig, position, 60, f"{len(read)}M", "*", 0, 0, read, "I" * len(read)))
    return records


def files(image, directory, variants, copies, contigs=("chr1", "chrX", "chrY"), extra=(), until=None):
    """Write the graph with its indexes for long reads, and the alignment, with the vg and the pysam of an image."""
    (directory / "graph.gfa").write_text(gfa(variants, contigs))
    (directory / "alignment.sam").write_text(sam([*alignments(copies, until=until), *extra], [(name, len(bases)) for name, bases in GENOME.items()]))
    in_image(image, directory, """vg gbwt --gbz-format --graph-name graph.gbz --gfa-input graph.gfa
vg autoindex --threads 2 --workflow lr-giraffe --gbz graph.gbz --prefix graph
python -Ic 'import pysam; pysam.view("--bam", "--no-PG", "--write-index", "-o", "alignment.bam##idx##alignment.bam.bai", "alignment.sam", catch_stdout=False)'
rm graph.gfa alignment.sam""", stderr=subprocess.DEVNULL)
    return {path.name: path for path in directory.iterdir()}


if __name__ == "__main__":
    image, *directories = sys.argv[1:]
    with tempfile.TemporaryDirectory() as work:
        for name, path in files(image, Path(work), KNOWN, COPIES, until=6000).items():
            for directory in directories:
                shutil.copy(path, Path(directory, name))
