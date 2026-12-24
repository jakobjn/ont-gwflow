"""Make a small synthetic pangenome: a genome, and a graph of it that holds the haplotypes of three made-up samples.

The graph is linear, as a Minigraph-Cactus graph is, and names its paths in the same way, such as GRCh38#0#chr1.
"""

import random

SAMPLES = [("A", 1), ("A", 2), ("B", 1), ("B", 2), ("C", 1), ("C", 2)]
# Large variants of haplotype A#1 as (contig, position from 0, reference bases removed, bases inserted).
INSERTION = ("chr1", 8000, 0, 300)
DELETION = ("chr1", 16000, 200, 0)

_source = random.Random("synthetic graph")


def _bases(length):
    return "".join(_source.choices("ACGT", k=length))


def _variants(contig, length):
    """Yield (position, reference length, alternative bases, haplotypes with it), in order."""
    large = {position: (removed, _bases(inserted), {("A", 1)})
             for name, position, removed, inserted in (INSERTION, DELETION) if name == contig}
    for position in range(500, length - 500, 500):
        if position in large:
            yield position, *large[position]
            continue
        kind = _source.choice(["substitution", "substitution", "insertion", "deletion"])
        old = GENOME[contig][position]
        new = {"substitution": "ACGT"["ACGT".index(old) - 1], "insertion": old + _bases(3), "deletion": ""}[kind]
        yield position, 1, new, set(_source.sample(SAMPLES, _source.randint(1, 5)))


# The graph lacks the second contig, as the graph of the human genome lacks the decoys.
GENOME = {"chr1": _bases(24000), "chrEBV": _bases(2000), "chr2": _bases(12000)}
# Bases of chr1 that chr2 repeats at its end, as (start, stop) on chr1.
REPEAT = (2000, 5500)
GENOME["chr2"] += GENOME["chr1"][slice(*REPEAT)]
VARIANTS = {contig: list(_variants(contig, len(GENOME[contig]))) for contig in ("chr1", "chr2")}


def haplotype(sample, number, contig, start=0, stop=None):
    """The sequence of one haplotype, such as A 1 chr1, between two positions of the genome that lie outside its variants."""
    stop = len(GENOME[contig]) if stop is None else stop
    bases = ""
    for position, length, new, carriers in VARIANTS[contig]:
        if start <= position < stop:
            bases += GENOME[contig][start:position]
            bases += new if (sample, number) in carriers else GENOME[contig][position:position + length]
            start = position + length
    return bases + GENOME[contig][start:stop]


def fasta():
    return "".join(f">{contig}\n{bases}\n" for contig, bases in GENOME.items())


def fasta_index():
    """What `samtools faidx` writes for the genome with one line for each contig."""
    lines, offset = [], 0
    for contig, bases in GENOME.items():
        offset += len(contig) + 2
        lines.append(f"{contig}\t{len(bases)}\t{offset}\t{len(bases)}\t{len(bases) + 1}\n")
        offset += len(bases) + 1
    return "".join(lines)


def gfa():
    """The graph in GFA 1.1, with a walk for every haplotype."""
    segments, links, walks = [], set(), []
    names = [("GRCh38", 0), *SAMPLES]

    def segment(bases):
        segments.append(bases)
        return len(segments)

    for contig, variants in VARIANTS.items():
        steps, end = {name: [] for name in names}, 0
        for position, length, new, carriers in [*variants, (len(GENOME[contig]), 0, "", set())]:
            shared = segment(GENOME[contig][end:position])
            old = length and segment(GENOME[contig][position:position + length])
            alternative = new and segment(new)
            for name in names:
                steps[name] += filter(None, [shared, alternative if name in carriers else old])
            end = position + length
        for (sample, number), walk in steps.items():
            links |= set(zip(walk, walk[1:]))
            total = sum(len(segments[step - 1]) for step in walk)
            walks.append(f"W\t{sample}\t{number}\t{contig}\t0\t{total}\t" + "".join(f">{step}" for step in walk))
    return "\n".join(["H\tVN:Z:1.1\tRS:Z:GRCh38", *(f"S\t{name}\t{bases}" for name, bases in enumerate(segments, 1)),
                      *(f"L\t{first}\t+\t{second}\t+\t0M" for first, second in sorted(links)), *walks, ""])


def vcf():
    """The variants of the graph, as `vg deconstruct` states them on GRCh38: with the base before each variant, and phased."""
    samples = sorted({sample for sample, _ in SAMPLES})
    lines = ["##fileformat=VCFv4.2", *(f"##contig=<ID={contig},length={len(bases)}>" for contig, bases in GENOME.items()),
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples])]
    for contig, variants in VARIANTS.items():
        for position, length, new, carriers in variants:
            before = GENOME[contig][position - 1]
            genotypes = ["|".join("1" if (sample, number) in carriers else "0" for number in (1, 2)) for sample in samples]
            lines.append("\t".join([contig, str(position), ".", before + GENOME[contig][position:position + length], before + new,
                                    ".", ".", ".", "GT", *genotypes]))
    return "\n".join([*lines, ""])
