"""Tag each read with its haplotype, and with the phase block in which this haplotype has a meaning.

It reads phased.vcf.gz, genome.fa, and alignment.bam, and writes haplotagged.bam with its index, and metrics.json. The output of LongPhase comes through a pipe,
so the disk has no second copy of it.
"""

import os
from bisect import bisect_left
from collections import Counter

TAGS = "HP", "PS", "PQ"  # The haplotype, its phase block, and LongPhase's confidence
UNJUDGED = 0x4 | 0x100  # LongPhase does not look at reads without a place, and at secondary alignments.
MIN_MAPPING_QUALITY = 1  # The default of LongPhase


def main(options):
    header, records = read_vcf("phased.vcf.gz", options["sample"])
    if not any(line.startswith("##INFO=<ID=UNPHASED,") for line in header):
        raise Refused("The callset is not one of longphase_phase, so its phase can be the one of a caller")
    # This version of LongPhase gives the reads of a deletion to the wrong haplotype, so the structural variants are left out. So is the methylation, because
    # the haplotypes are there to compare it.
    small = [record for record in records if "|" in record.values.split(":", 1)[0] and "SVTYPE=" not in record.info]
    write_calls("small.vcf", read_contigs(), ((*record[:5], ".", "PASS", ".", "GT:PS", f"{record.values.split(':', 1)[0]}:{block_of(record)}") for record in small))
    counts = tag(small, options["cores"])
    before, after = (pysam.idxstats(name) for name in ("alignment.bam", "haplotagged.bam"))
    if before != after or counts.total() != sum(int(number) for line in before.splitlines() for number in line.split("\t")[2:]):
        raise Refused("The numbers do not add up: the haplotagged alignment has another number of reads than the alignment")
    with open("metrics.json", "w") as output:
        json.dump({"schema_version": 1, "alignments": {name: counts[name] for name in ("tagged", "several_blocks", "untagged")}}, output, indent=2)
        output.write("\n")


def block_of(record):
    return int(record.values.split(":")[record.keys.split(":").index("PS")])


class Blocks:
    """The variants that have a phase by contig, to find the block of a read."""

    def __init__(self, records):
        self.contigs = {}
        for record in records:
            positions, blocks, _ = self.contigs.setdefault(record.chromosome, ([], [], []))
            positions.append(int(record.position) - 1)
            blocks.append(block_of(record))
        for positions, blocks, ends in self.contigs.values():
            # For each variant, the first one after it that is in another block
            ends[:] = [len(blocks)] * len(blocks)
            for number in range(len(blocks) - 2, -1, -1):
                ends[number] = ends[number + 1] if blocks[number] == blocks[number + 1] else number + 1

    def only_one(self, read):
        """The block of all variants between the ends of a read, or None if they are in several blocks, or if there is none."""
        positions, blocks, ends = self.contigs.get(read.reference_name, ([], [], []))
        first, end = bisect_left(positions, read.reference_start), bisect_left(positions, read.reference_end)
        return blocks[first] if first < end <= ends[first] else None


def tag(small, cores):
    """Let LongPhase tag the reads, and correct its tags on the way to the disk. Return the number of reads by what became of them.

    LongPhase gives a read the block of the first variant after its start, also if other variants decided the haplotype. A haplotype only has a meaning in its
    own block, so a read that reaches two of them gets none. LongPhase also leaves old tags on the reads that it does not look at.
    """
    blocks, counts, threads = Blocks(small), Counter(), max(1, cores // 2)
    source, sink = os.pipe()
    os.symlink(f"/proc/self/fd/{sink}", "longphase.bam")
    with open("haplotag.log", "w") as log:
        process = subprocess.Popen(
            ["longphase", "haplotag", "-s", "small.vcf", "-b", "alignment.bam", "-r", "genome.fa", "-t", str(threads), "-q", str(MIN_MAPPING_QUALITY),
             "--tagSupplementary", "-o", "longphase"], stdout=log, stderr=subprocess.STDOUT, pass_fds=[sink])
    os.close(sink)
    try:
        with os.fdopen(source, "rb") as pipe, pysam.AlignmentFile(pipe, "rb", check_sq=False) as reads:
            with pysam.AlignmentFile("haplotagged.bam", "wb", template=reads, threads=threads) as output:
                for read in reads:
                    judged = not read.flag & UNJUDGED and read.mapping_quality >= MIN_MAPPING_QUALITY and read.has_tag("HP")
                    block = blocks.only_one(read) if judged else None
                    if block:
                        read.set_tag("PS", block, "i")
                    else:
                        for name in TAGS:
                            read.set_tag(name, None)
                    counts["tagged" if block else "several_blocks" if judged else "untagged"] += 1
                    output.write(read)
    except Exception:
        process.kill()
        process.wait()
        raise
    check_log("haplotag", process.wait())
    pysam.index("-@", str(threads), "haplotagged.bam")
    return counts


if __name__ == "__main__":
    run(main)
