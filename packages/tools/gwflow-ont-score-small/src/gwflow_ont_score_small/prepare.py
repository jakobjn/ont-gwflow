"""Write the small variants of a truth set or a callset in the one form that both scorers read in the same way.

A Task pipes a VCF through the text of this file with the Python of its image, so it uses only the standard library.
"""

import json
import re
import sys

SEQUENCE = re.compile("[ACGTNRYSWKMBDHV]+", re.IGNORECASE)
# GRCh38 has a few bases that are open, such as a B, and a caller can write N there. The scorers lose variants with such a base, so it is N everywhere.
OPEN = re.compile("[RYSWKMBDHV]", re.IGNORECASE)
# The phase set of variants whose phase holds for the whole chromosome. A numbered one becomes twice its number, and a variant without a phase
# gets an odd one of its own. vcfdist gives 0 to homozygous variants, which have none.
WHOLE_CHROMOSOME = 2


class Prepared:
    """Changes one record after another. `counts` says what was left out, and what was changed."""

    def __init__(self, filters, min_sv_length):
        self.filters, self.min_sv_length = filters, min_sv_length
        self.counts = dict.fromkeys(["records", "not_pass", "no_alternative", "symbolic", "large", "scored",
                                     "haploid", "half_missing", "spanning_deletion", "unphased"], 0)
        self.chromosome, self.ends = None, [0, 0]  # The last changed base of each copy so far.

    def convert(self, line):
        """The record in the common form, or None if it is not scored."""
        chromosome, position, _, ref, alt, quality, passed, _, keys, values, *others = line.rstrip("\n").split("\t")
        if others:
            sys.exit("The file has more than one sample.")
        self.counts["records"] += 1
        if not self.filters.issuperset(passed.split(";")):
            return self.leave_out("not_pass")
        call = dict(zip(keys.split(":"), values.split(":")))
        genotype, alleles = call.get("GT", "."), [without_open_bases(allele) for allele in (ref, *alt.split(","))]
        copies = [None if number == "." else int(number) for number in re.split("[/|]", genotype)]
        if len(copies) > 2:
            sys.exit(f"{chromosome}:{position} has a genotype with {len(copies)} copies.")
        # `*` says that a deletion in another record covers the site, so this record has nothing to add for that copy.
        spanned = any(copy and alleles[copy] == "*" for copy in copies)
        copies = [0 if copy and alleles[copy] == "*" else copy for copy in copies]
        if not any(copies):
            return self.leave_out("no_alternative")
        if not all(SEQUENCE.fullmatch(alleles[copy]) for copy in copies if copy):
            return self.leave_out("symbolic")
        # The same rule as in gwflow-ont-longcalld: the longest allele of a record decides, whoever carries it.
        if max(abs(len(allele) - len(ref)) for allele in alleles if SEQUENCE.fullmatch(allele)) >= self.min_sv_length:
            return self.leave_out("large")
        self.counts["scored"] += 1
        self.counts["spanning_deletion"] += spanned
        if len(copies) == 1:
            self.counts["haploid"] += 1
            copies *= 2
        elif None in copies:
            self.counts["half_missing"] += 1
            copies = [copy or 0 for copy in copies]
        copies, phase_set = self.phase(chromosome, int(position), len(ref), copies, "|" in genotype, call.get("PS", "."))
        return "\t".join([chromosome, position, ".", alleles[0], ",".join(alleles[1:]), quality, "PASS", ".", "GT:PS", f"{copies[0]}|{copies[1]}:{phase_set}"])

    def leave_out(self, reason):
        self.counts[reason] += 1

    def phase(self, chromosome, position, length, copies, phased, phase_set):
        """Give a heterozygous variant without a phase an arbitrary one, but not on a copy where another variant already changes the same bases."""
        if chromosome != self.chromosome:
            self.chromosome, self.ends = chromosome, [0, 0]
        if copies[0] == copies[1]:
            phase_set = "."
        elif phased:
            phase_set = 2 * int(phase_set) if phase_set.isdigit() else WHOLE_CHROMOSOME
        else:
            self.counts["unphased"] += 1
            phase_set = 2 * position + 1
            if 0 in copies:
                only_first_is_free = self.ends[0] < position <= self.ends[1]
                copies = [sum(copies), 0] if only_first_is_free else [0, sum(copies)]
        self.ends = [max(end, position + length - 1) if copy else end for end, copy in zip(self.ends, copies)]
        return copies, phase_set


def without_open_bases(allele):
    """An allele with N for each open base. A symbolic allele stays as it is."""
    return OPEN.sub("N", allele) if SEQUENCE.fullmatch(allele) else allele


def main(role, min_sv_length, index, *filters):
    prepared = Prepared(set(filters), min_sv_length)
    print("##fileformat=VCFv4.2")
    with open(index) as contigs:
        for name, length, *_ in (line.split("\t") for line in contigs):
            print(f"##contig=<ID={name},length={length}>")
    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    print('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Twice the phase set, or an odd number if the phase is arbitrary">')
    print(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{role.upper()}")
    for line in sys.stdin:
        if not line.startswith("#") and (record := prepared.convert(line)):
            print(record)
    with open("counts.json", "w") as stream:
        json.dump(prepared.counts, stream)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), *sys.argv[3:])
