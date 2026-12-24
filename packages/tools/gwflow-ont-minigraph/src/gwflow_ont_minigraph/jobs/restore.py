"""Give the records of vg the tags of their reads back, under a header of our own. Stop if a read changed or is missing."""

import json
import sys
import zlib

COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
UNMAPPED, REVERSE, SUPPLEMENTARY = 0x4, 0x10, 0x800

write = sys.stdout.buffer.write
with open("header.sam", "rb") as header:
    write(header.read())
reads = projected = supplementary = 0
for line in sys.stdin.buffer:
    if line.startswith(b"@"):
        continue
    fields = line.rstrip(b"\n").split(b"\t")
    flag, bases, qualities = int(fields[1]), fields[9].upper(), fields[10]
    position = next(number for number, field in enumerate(fields) if field.startswith(b"zt:Z:"))
    checksum, _, tags = fields[position][5:].partition(b",")
    if flag & REVERSE:
        bases, qualities = bases.translate(COMPLEMENT)[::-1], qualities[::-1]
    if zlib.crc32(qualities, zlib.crc32(bases)) != int(checksum):
        sys.exit(f"vg changed the bases or the qualities of read {fields[0].decode()}")
    fields[position] = tags.replace(b"%20", b" ").replace(b"%09", b"\t").replace(b"%25", b"%")
    write(b"\t".join(fields) + b"\n")
    if flag & SUPPLEMENTARY:
        supplementary += 1
    else:
        reads += 1
        projected += not flag & UNMAPPED

# The script before vg writes this file when it has passed on the last read.
with open("counts.json") as file:
    count = json.load(file)
# A secondary alignment would be one read too many. It has no bases, so its methylation tags would be invalid.
if reads != count["reads"]:
    sys.exit(f"vg returned {reads} records that are not supplementary for {count['reads']} reads")
with open("projection.json", "w") as file:
    json.dump({"schema_version": 1, **count, "projected": projected, "supplementary_alignments": supplementary}, file, indent=2)
    file.write("\n")
