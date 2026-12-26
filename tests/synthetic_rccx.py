"""Invent a small graph like that of Parakit, and reads of people with these modules. Only the places and the known variants are real."""

import json
import random

CHROMOSOME = "chr6"
FLANK = 20_000
MODULE = 32_800
SECOND = 32_013_273  # Where the second module starts. The gene CYP21A2 has its real place in it.
START = SECOND - MODULE - FLANK  # The place of the first base of the graph
STEP = 200  # The modules differ at every STEP bases.
CLINVAR = """chr\tstart\tend\tref\talt\tid\tnuc.change\tprot.change\tclnsig
6\t32039426\t32039426\tT\tA\t27189\t518T>A\tIle173Asn\tConflicting classifications of pathogenicity
6\t32040110\t32040110\tG\tT\t27190\t844G>T\tVal282Leu\tPathogenic/Likely pathogenic
6\t32040535\t32040535\tC\tT\t27191\t1069C>T\tArg357Trp\tPathogenic
"""
# The offset of each known variant in the module, with the base of the gene and that of the pseudogene. The last variant is not in the graph.
KNOWN = {32039426 - 1 - SECOND: ("T", "A"), 32040110 - 1 - SECOND: ("G", "T")}


def _bases(name, length):
    return "".join(random.Random(name).choices("ACGT", k=length))


def _modules():
    """The shared sequence, and the bases of both modules where they differ."""
    source, shared = random.Random("differences"), _bases("module", MODULE)
    places = {place for place in range(STEP, MODULE - 100, STEP) if all(abs(place - known) > 50 for known in KNOWN)}
    differences = {}
    for place in sorted(places | KNOWN.keys()):
        second, first = KNOWN.get(place) or source.sample("ACGT", 2)
        differences[place] = first, second
    return shared, differences


SHARED, DIFFERENCES = _modules()
LEFT, RIGHT = _bases("left", FLANK), _bases("right", FLANK)


def module(kinds):
    """The sequence of a module. `kinds` maps an offset to the module, 1 or 2, whose bases it has from there on."""
    bases, kind = list(SHARED), None
    for place, pair in DIFFERENCES.items():
        kind = kinds[max(start for start in kinds if start <= place)]
        bases[place] = pair[kind - 1]
    return "".join(bases)


def haplotype(*modules):
    return LEFT + "".join(map(module, modules)) + RIGHT


FIRST_MODULE, SECOND_MODULE = {0: 1}, {0: 2}
NORMAL = haplotype(FIRST_MODULE, SECOND_MODULE)


def graph_files():
    """The files of the reference bundle by name, in the formats of Parakit 0.2.0."""
    nodes, links = [("1", LEFT, 0, 0, "1", "ref")], []
    start, previous = 0, ["1"]

    def add(sequence, places, reference_node, kind):
        nodes.append((str(len(nodes) + 1), sequence, *places, reference_node, kind))
        return nodes[-1][0]

    def both(place):
        return FLANK + place, FLANK + MODULE + place

    for place, pair in [*DIFFERENCES.items(), (MODULE, None)]:
        # The first and the last piece of the module are where a path goes from one module to the next.
        kind = "cyc_l" if not start else "cyc_r" if place == MODULE else "none"
        shared = add(SHARED[start:place], both(start), str(len(nodes) + 1), kind)
        links += [(node, shared) for node in previous]
        if pair:
            previous = [add(base, (both(place)[number],) * 2, shared, f"c{number + 1}") for number, base in enumerate(pair)]
            links += [(shared, node) for node in previous]
        start = place + 1
    links += [(shared, "2"), (shared, add(RIGHT, (FLANK + 2 * MODULE,) * 2, str(len(nodes) + 1), "ref"))]
    header = "node size seq ref c1 c2 rpos_min rpos_max rnode class".split()
    rows = [(name, len(bases), bases[:10], int(kind != "c1" and kind != "c2") + 1, int(kind != "c2"), int(kind != "c1"), first, second, own, kind)
            for name, bases, first, second, own, kind in nodes]
    return {
        "graph.gfa": "".join(["H\tVN:Z:1.1\n", *(f"S\t{name}\t{bases}\n" for name, bases, *_ in nodes), *(f"L\t{one}\t+\t{other}\t+\t0M\n" for one, other in links)]),
        "nodes.tsv": "".join("\t".join(map(str, row)) + "\n" for row in [header, *rows]),
        "config.json": json.dumps({"c1": f"{CHROMOSOME}:{SECOND - MODULE}-{SECOND}", "c2": f"{CHROMOSOME}:{SECOND}-{SECOND + MODULE}", "flank_size": FLANK, "method": "mc"}) + "\n",
        "clinvar.tsv": CLINVAR,
    }


def reads(name, haplotypes, depth=12, length=15_000, errors=0.01):
    """SAM text with the reads of a person. Each has the place where it comes from, and so roughly that of an aligner. `depth` is that of one copy."""
    source, records = random.Random(name), []
    for number, sequence in enumerate(haplotypes):
        for index in range(round(depth * len(sequence) / length)):
            size = round(source.gauss(length, length / 5))
            # Some reads go over the ends, so that the depth is even.
            start = source.randint(-size // 2, len(sequence) - size // 2)
            bases = sequence[max(start, 0):start + size]
            bases = "".join(source.choice(["", base * 2, source.choice("ACGT")]) if source.random() < errors else base for base in bases)
            records.append((START + max(start, 0), f"{name}_{number}_{index}", bases))
    header = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{CHROMOSOME}\tLN:170805979\n"
    return header + "".join(f"{read}\t0\t{CHROMOSOME}\t{place + 1}\t60\t{len(bases)}M\t*\t0\t0\t{bases}\t{'5' * len(bases)}\n" for place, read, bases in sorted(records))
