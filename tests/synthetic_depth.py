"""Alignments whose depth is known, for the callers of copy-number variants. The reads have no bases, which these callers never look at."""

import random

READ_LENGTH = 2000
# Ways to damage a BAM file. Some tools report success for each of them.
DAMAGE = {
    "cut in the middle": lambda content: content[:len(content) // 2],
    "no end marker": lambda content: content[:-28],
    "changed in the middle": lambda content: content[:len(content) // 2] + bytes(8) + content[len(content) // 2 + 8:],
}


def reads(depths, *, seed=1, mapping_quality=60):
    """Records for `in_image.sam`. `depths` gives (start, end, reads per 1,000 bases) for the stretches of each chromosome.

    The middle of a read decides where it counts. The places are random, as those of real reads. No read goes past the end of the last stretch.
    """
    places = random.Random(seed)
    for chromosome, stretches in depths.items():
        last = max(end for _, end, _ in stretches) - READ_LENGTH + 1
        for start, end, per_kilobase in stretches:
            for number in range(round((end - start) * per_kilobase / 1000)):
                middle = places.randrange(start, end)
                first = min(max(1, middle - READ_LENGTH // 2), last)
                yield (f"{chromosome}_{start}_{number}", 0, chromosome, first, mapping_quality, f"{READ_LENGTH}M", "*", 0, 0, "*", "*")


def genome(lengths, *, seed=1):
    """A FASTA file and its index. Blocks of 1,000 bases have between 35% and 50% G and C, because the callers correct for it."""
    blocks = random.Random(seed)
    fasta, index = [], []
    offset = 0
    for name, length in lengths.items():
        header = f">{name}\n"
        text = "".join(("GC" * share + "AT" * (50 - share))[:100] + "\n"
                       for _ in range(0, length, 1000) for share in [blocks.choice((17, 20, 22, 25))] * 10)
        offset += len(header)
        index.append(f"{name}\t{length}\t{offset}\t100\t101\n")
        fasta += [header, text]
        offset += len(text)
    return "".join(fasta), "".join(index)
