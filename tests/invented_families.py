"""Invent the genomes of a family, and what the callers find in each person at a given depth. Nothing here is real.

A person is a pair of copies of each chromosome, and a copy is the tuple of its alleles at the sites of the family. The genotypes come from invented reads, so few reads make the same errors as in a real sample.
"""

import math
import random

from evidence_files import compressed

LENGTH = 20_000_000
AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
CONTIGS = dict.fromkeys(AUTOSOMES, LENGTH)
READ_ERROR = 0.02
MIN_QUALITY = 20
HEADER = "".join(["##fileformat=VCFv4.2\n", *(f"##contig=<ID={name},length={length}>\n" for name, length in CONTIGS.items())])


class Family:
    """The people of a family, by their role. Their genomes can differ at a site every `spacing` bases."""

    def __init__(self, seed=1, spacing=20_000):
        self.random = random.Random(seed)
        self.sites = range(10_000, LENGTH, spacing)
        # Common variants are where two strangers differ. So a site has its own frequency, and rare ones are the most frequent.
        self.frequency = {name: [self.random.betavariate(0.6, 1.2) for _ in self.sites] for name in AUTOSOMES}
        grandparents = [self.founder() for _ in range(4)]
        self.father, self.mother = self.child_of(*grandparents[:2]), self.child_of(*grandparents[2:])
        self.uncle = self.child_of(*grandparents[:2])
        self.stranger = self.founder()
        self.child, self.brother = self.child_of(self.mother, self.father), self.child_of(self.mother, self.father)

    def founder(self):
        return {name: tuple(tuple(int(self.random.random() < share) for share in self.frequency[name]) for _ in range(2)) for name in AUTOSOMES}

    def child_of(self, first, second):
        return {name: (self.passed_on(first[name]), self.passed_on(second[name])) for name in AUTOSOMES}

    def passed_on(self, copies):
        """One copy with one crossover on average, as on a chromosome of 100 cM."""
        side, copy = self.random.randrange(2), []
        for number in range(len(self.sites)):
            if self.random.random() < 1 / len(self.sites):
                side = 1 - side
            copy.append(copies[side][number])
        return tuple(copy)

    def calls(self, person, depth, sexes="XX", records=(), copies={}, min_quality=MIN_QUALITY):
        """The genotypes and their quality at this mean depth, as (callset, callable places, findings). `records` are more lines for the callset."""
        lines, places = [*records], []
        for name, (first, second) in person.items():
            unsure = []
            for position, *alleles in zip(self.sites, first, second):
                reads = self.poisson(depth)
                shows = sum(self.random.random() < (1 - READ_ERROR if self.random.choice(alleles) else READ_ERROR) for _ in range(reads))
                genotype, quality = called(reads, shows)
                if genotype:
                    zygosity = "homozygous" if genotype == 2 else "heterozygous"
                    lines.append([name, position, f"{name}_{position}", "A", "G", "50", "PASS", f"CLASS=small;EXPECTED_COPIES=2;ZYGOSITY={zygosity}", "GT:GQ", f"{'1/1' if genotype == 2 else '0/1'}:{quality}"])
                if quality < min_quality:
                    unsure.append(position)
            start = 0
            for position in [*unsure, LENGTH + 1]:
                if start < position - 1:
                    places.append(f"{name}\t{start}\t{position - 1}\n")
                start = position
        order = [*CONTIGS]
        lines.sort(key=lambda line: (order.index(line[0]), line[1]))
        text = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + "".join("\t".join(map(str, line)) + "\n" for line in lines)
        return compressed(text), compressed("".join(places)), findings(sexes, copies)

    def poisson(self, mean):
        limit, number, product = math.exp(-mean), 0, self.random.random()
        while product > limit:
            number += 1
            product *= self.random.random()
        return number


def called(reads, shows):
    """The most likely number of copies with the variant, and how sure it is compared with the next one."""
    likely = sorted(((shows * math.log10(share) + (reads - shows) * math.log10(1 - share), copies) for copies, share in ((0, READ_ERROR), (1, 0.5), (2, 1 - READ_ERROR))), reverse=True)
    return likely[0][1], min(int(10 * (likely[0][0] - likely[1][0])), 99)


def findings(sexes="XX", copies={}):
    """The parts of findings.json that the family steps read, without any module."""
    numbers = dict.fromkeys(AUTOSOMES, 2) | {"chrX": sexes.count("X"), "chrY": sexes.count("Y")} | {"pseudoautosomal": len(sexes)}
    if sexes == "not_confident":
        numbers |= dict.fromkeys(("chrX", "chrY", "pseudoautosomal"))
    return {"schema_version": 1, "sex_chromosomes": sexes, "copies": [{"name": name, "copies": number} for name, number in (numbers | copies).items()], "modules": []}
