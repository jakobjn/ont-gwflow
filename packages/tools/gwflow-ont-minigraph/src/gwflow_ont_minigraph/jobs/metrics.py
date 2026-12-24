"""Pass on the GAF of minigraph without the reads that did not align, and write how all reads align."""

import json
import sys
from collections import Counter
from itertools import groupby


def covered(intervals):
    """Count the bases of a read that lie in at least one of its alignments."""
    total = end = 0
    for start, stop in sorted(intervals):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


count = Counter(dict.fromkeys(
    ("reads", "bases", "aligned_reads", "split_reads", "aligned_bases", "matches", "alignment_columns"), 0))
qualities = Counter()
lines = (line.split(b"\t", 12) for line in sys.stdin.buffer)
for _, records in groupby(lines, key=lambda fields: fields[0]):
    records = list(records)
    length = int(records[0][1])
    count.update(reads=1, bases=length)
    if records[0][5] == b"*":
        continue
    quality = int(max(records, key=lambda fields: int(fields[9]))[11])
    qualities[quality, "reads"] += 1
    qualities[quality, "bases"] += length
    count.update(aligned_reads=1, split_reads=len(records) > 1, matches=sum(int(fields[9]) for fields in records),
                 aligned_bases=covered((int(fields[2]), int(fields[3])) for fields in records),
                 alignment_columns=sum(int(fields[10]) for fields in records))
    sys.stdout.buffer.writelines(b"\t".join(fields) for fields in records)

steps = [{"from": quality} | {name: qualities[quality, name] for name in ("reads", "bases")}
         for quality in sorted({quality for quality, _ in qualities})]
with open(sys.argv[1], "w") as file:
    json.dump({"schema_version": 1, **count, "by_mapping_quality": steps}, file, indent=2)
    file.write("\n")
