"""Call copy-number variants on chrX and chrY with the CNVpytor library. The Task carries this text in its command.

Usage: call.py PARAMETERS, where PARAMETERS is a JSON object. It reads alignment.bam, genome.fa, par.bed, and karyotype.json.

CNVpytor compares a region with the depth of its chromosome. The pseudoautosomal regions have another number of copies than the rest of chrX,
so each region is called on its own: its bins are cut out of the chromosome, and the positions are shifted back afterwards.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pysam
from cnvpytor.genome import Genome
from cnvpytor.root import Root
from cnvpytor.utils import gc_at_compress, gc_at_decompress
from cnvpytor.version import __version__

UNIT = 100  # CNVpytor counts reads in steps of 100 bases.
GC_CORRECTED = 0x10
AUTOSOMES, SEX_CHROMOSOMES = 0x01 | GC_CORRECTED, 0x02 | GC_CORRECTED
MEAN, DEVIATION = 4, 5  # The positions in CNVpytor's "RD stat".
CALL_LIMIT = 0.25  # CNVpytor calls a depth that is this far from the normal one, or twice as far on a chromosome with one copy.
COLUMNS = ["type", "chromosome", "start", "end", "size", "depth_ratio", "p_value", "p_value_tail", "p_value_middle", "p_value_middle_tail",
           "low_mapq_fraction", "gap_fraction", "distance_to_gap"]


def main():
    parameters = json.loads(sys.argv[1])
    # Without them, CNVpytor looks for reference files that its package does not include.
    Genome.reference_genomes.clear()
    with pysam.AlignmentFile("alignment.bam") as alignment:
        lengths = {name: alignment.get_reference_length(name) for name in ("chrX", "chrY")}
    counts = Root("counts.pytor", create=True, max_cores=1)
    try:
        counts.rd(["alignment.bam"], chroms=list(lengths))
    except SystemExit:  # CNVpytor ends with success if the file is damaged.
        sys.exit("CNVpytor could not read the whole alignment")
    counts.gc("genome.fa", chroms=list(lengths))

    regions, calls, rows = [], [], []
    for chromosome, start, end, copies, reason in expected(json.loads(Path("karyotype.json").read_text()), lengths):
        content = Region(counts, chromosome, start, end)
        if not content.bases:
            continue  # The reference has only gaps here.
        found, doubt = ([], None) if copies == 0 else judged(content, copies, parameters["bin_size"])
        left_out = []
        for row in found:
            row["passed"] = not doubt and row["p_value"] < parameters["max_p_value"]
            if row["passed"] and (why := misleading(row, parameters)):
                row["passed"] = False
                left_out.append((row["start"], row["end"], why))
            rows.append(row)
            if row["passed"]:
                calls.append({"chromosome": chromosome, "start": row["start"], "end": row["end"],
                              "type": {"deletion": "DEL", "duplication": "DUP"}[row["type"]],
                              "copies": None if copies is None else round(row["depth_ratio"] * copies, 3)})
        parts = [(start, end, doubt or reason)] if doubt or reason else split(start, end, left_out)
        regions += [{"chromosome": chromosome, "start": first, "end": last, "expected_copies": copies, "reason": why} for first, last, why in parts]

    with open("cnvpytor.tsv", "w", newline="") as table:
        writer = csv.DictWriter(table, [*COLUMNS, "passed"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    write("calls.json", {"schema_version": 1, "caller": "cnvpytor", "regions": regions, "calls": calls})
    write("versions.json", {"cnvpytor": __version__})


def misleading(row, parameters):
    """Why a change of the depth says nothing, or None."""
    if row["gap_fraction"] >= parameters["max_gap_fraction"]:
        return "The depth differs here, but too many bases of the reference are unknown to judge it."
    if row["low_mapq_fraction"] >= parameters["max_low_mapq_fraction"]:
        return "The depth differs here, but too many reads here also fit somewhere else to judge it."
    return None


def split(start, end, left_out):
    """A region in parts: those that were judged, and the calls that are left out with their reasons."""
    for first, last, why in sorted(left_out):
        if start < first:
            yield start, first, None
        yield first, last, why
        start = last
    if start < end:
        yield start, end, None


def judged(content, copies, bin_size):
    """The calls of CNVpytor in a region, and the reason not to trust them, or None."""
    median = content.median_bin(bin_size)
    if not median:
        return [], "The median bin has no reads, so there is no normal depth to compare with."
    normal, found = content.call(copies, bin_size)
    # With few reads in a bin, CNVpytor can take a wrong depth for normal. Then the median bin would be a variant itself.
    if abs(median - normal) < CALL_LIMIT * normal:
        return found, None
    return found, f"CNVpytor takes {normal:.1f} reads in a bin for normal, but the median bin has {median:g}. So its calls are left out."


def expected(karyotype, lengths):
    """Each region with its expected number of copies. The pseudoautosomal regions of chrY are masked, so their reads are on chrX."""
    sex_chromosomes = karyotype["sex_chromosomes"]
    unknown = None
    if sex_chromosomes == "not_confident":
        unknown = f"The number of copies of chrX and chrY is not confident. {karyotype['reason']}"
    shared = [line.split()[:3] for line in Path("par.bed").read_text().splitlines()]
    for chromosome, length in lengths.items():
        excluded = joined_across_gaps(chromosome, sorted((int(start), int(end)) for name, start, end in shared if name == chromosome))
        if not excluded:
            raise SystemExit(f"par.bed has no region on {chromosome}")
        position = 0
        for start, end in [*excluded, (length, length)]:
            pieces = [(position, start, sex_chromosomes.count(chromosome[-1]))]
            if chromosome == "chrX":
                pieces.append((start, end, len(sex_chromosomes)))
            for first, last, copies in pieces:
                if last > first:
                    absent = None if copies else "The karyotype has no copy of this chromosome, so there is no depth to compare with."
                    yield (chromosome, first, last, None, unknown) if unknown else (chromosome, first, last, copies, absent)
            position = end


def joined_across_gaps(chromosome, parts):
    """Join the parts with only unknown bases between them. The published files list the parts of a pseudoautosomal region between its gaps."""
    regions = []
    with pysam.FastaFile("genome.fa") as genome:
        for start, end in parts:
            if regions and not genome.fetch(chromosome, regions[-1][1], start).strip("Nn"):
                start, _ = regions.pop()
            regions.append((start, end))
    return regions


class Region:
    """The part of a chromosome that CNVpytor sees as if it were a whole one."""

    def __init__(self, counts, chromosome, start, end):
        self.chromosome, self.start, self.end = chromosome, start, end
        first, last = -(-start // UNIT), end // UNIT  # Only the units that lie in the region as a whole
        self.offset = first * UNIT
        self.reads, self.unique_reads = (depth[first:last] for depth in counts.io.read_rd(chromosome))
        self.gc, self.at = (np.asarray(content[first:last]) for content in gc_at_decompress(counts.io_gc.get_signal(chromosome, None, "GC/AT")))
        self.bases = sum(self.gc) + sum(self.at)

    def median_bin(self, bin_size):
        """The reads in the median bin without gaps, or 0 if there is no such bin."""
        units = bin_size // UNIT
        bins = len(self.reads) // units
        reads, known = (values[:bins * units].reshape(bins, units).sum(axis=1, dtype=int) for values in (self.reads, self.gc + self.at))
        reads = reads[known == bin_size]
        return float(np.median(reads)) if len(reads) else 0

    def call(self, copies, bin_size):
        """The depth that CNVpytor takes for normal, and the rows of its table."""
        region = Root(f"{self.chromosome}_{self.start}.pytor", create=True, max_cores=1)
        region.io.save_rd(self.chromosome, self.reads, self.unique_reads, chromosome_length=self.end - self.offset)
        region.io.create_signal(self.chromosome, None, "GC/AT", gc_at_compress(self.gc, self.at))
        region.calculate_histograms([bin_size])
        region.partition([bin_size])
        depth = region.io.get_signal(None, bin_size, "RD stat", SEX_CHROMOSOMES)[:]
        normal = float(depth[MEAN])
        if copies:
            # CNVpytor asks for a larger change on a chromosome with one copy, which it recognizes by the depth of the autosomes.
            # They are not read here, but the karyotype tells how their two copies relate to this region.
            depth[[MEAN, DEVIATION]] *= 2 / copies
            region.io.create_signal(None, bin_size, "RD stat", depth, flags=AUTOSOMES)
        rows = [dict(zip(COLUMNS, values, strict=True)) for values in region.call([bin_size])[bin_size]]
        # CNVpytor counts from 1, and its last bin can reach past the end.
        return normal, [row | {"start": int(row["start"]) - 1 + self.offset, "end": min(int(row["end"]) + self.offset, self.end)} for row in rows]


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
