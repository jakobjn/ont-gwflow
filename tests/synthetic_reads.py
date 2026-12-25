"""Make small synthetic uBAM files as MinKNOW writes them. Never put real reads in a test.

The header and tag layout follows Oxford Nanopore's output specification for BAM files:
https://software-docs.nanoporetech.com/output-specifications/latest/read_formats/bam/
"""

import random
import struct
import uuid
import zlib

MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
MODIFIED = f"{MODEL}_5mCG_5hmCG@v2"
END = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
BLOCK = 65280


def run_id(seed):
    """MinKNOW identifies a run by a random UUID."""
    return str(uuid.UUID(int=random.Random(f"run {seed}").getrandbits(128)))


def read_group(run, sample="LAB-1", model=MODEL, modified=MODIFIED, **fields):
    """One @RG line. MinKNOW gives the sample ID as LB, and SM only for a barcoded library."""
    description = f"runid={run} basecall_model={model}" + (f" modbase_models={modified}" if modified else "")
    fields = {"ID": f"{run}_{model}", "PL": "ONT", "PM": "1A", "PU": "PAA12345", "LB": sample, "DS": description} | fields
    return "\t".join(["@RG", *(f"{name}:{value}" for name, value in fields.items() if value is not None)])


def make_reads(seed, count, group, lengths=None, sequences=None):
    """Reads with random or given bases, all belonging to the read group of a given header line."""
    source = random.Random(f"reads {seed}")
    reads = []
    for number in range(count):
        if sequences:
            bases = sequences[number]
        else:
            bases = "".join(source.choices("ACGT", k=lengths[number] if lengths else source.randint(20, 60)))
        length = len(bases)
        sites = [index for index in range(length - 1) if bases[index:index + 2] == "CG"]
        cytosines = [index for index in range(length) if bases[index] == "C"]
        ranks = [cytosines.index(site) for site in sites]
        skips = "".join(f",{rank - previous - 1}" for previous, rank in zip([-1, *ranks], ranks))
        reads.append({
            "name": str(uuid.UUID(int=source.getrandbits(128))),
            "bases": bases,
            "qualities": [source.randint(2, 40) for _ in range(length)],
            "tags": [("qs", "f", 14.5), ("ns", "i", 70000 + number), ("ts", "i", 10), ("ch", "S", 300),
                     ("mx", "C", 2), ("RG", "Z", group.split("\t")[1].removeprefix("ID:")),
                     ("MN", "i", length), ("MM", "Z", f"C+h?{skips};C+m?{skips};"),
                     ("ML", "B", [source.randint(0, 255) for _ in range(2 * len(sites))])],
        })
    return reads


def without_tags(read, *names):
    return read | {"tags": [tag for tag in read["tags"] if tag[0] not in names]}


def with_quality(read, quality):
    """The read with another mean Q-score in its `qs` tag."""
    return read | {"tags": [("qs", "f", quality) if tag[0] == "qs" else tag for tag in read["tags"]]}


def ubam(reads, *groups, references=(), aligned=False):
    """The bytes of a BAM file. Aligned reads are placed on the first reference."""
    header = "\n".join(["@HD\tVN:1.6\tSO:unknown", *(f"@SQ\tSN:{name}\tLN:{length}" for name, length in references),
                        *groups, "@PG\tID:basecaller\tPN:dorado\tVN:1.1.1", ""]).encode()
    content = b"BAM\1" + struct.pack("<I", len(header)) + header + struct.pack("<I", len(references))
    for name, length in references:
        content += struct.pack("<I", len(name) + 1) + name.encode() + b"\0" + struct.pack("<I", length)
    content += b"".join(_record(read, aligned) for read in reads)
    return b"".join(_block(content[start:start + BLOCK]) for start in range(0, len(content), BLOCK)) + END


def _record(read, aligned):
    length = len(read["bases"])
    codes = [1 << "ACGT".index(base) for base in read["bases"]] + [0] * (length % 2)
    record = struct.pack("<iiBBHHHIiii", *((0, 0, len(read["name"]) + 1, 60, 4681, 1, 0) if aligned
                                           else (-1, -1, len(read["name"]) + 1, 0, 4680, 0, 4)), length, -1, -1, 0)
    record += read["name"].encode() + b"\0" + (struct.pack("<I", length << 4) if aligned else b"")
    record += bytes(high << 4 | low for high, low in zip(codes[::2], codes[1::2])) + bytes(read["qualities"])
    for name, kind, value in read["tags"]:
        record += (name + kind).encode()
        if kind == "Z":
            record += value.encode() + b"\0"
        elif kind == "A":
            record += value
        elif kind == "B":
            record += b"C" + struct.pack("<I", len(value)) + bytes(value)
        else:
            record += struct.pack("<" + {"C": "B", "S": "H", "I": "I", "i": "i", "f": "f"}[kind], value)
    return struct.pack("<I", len(record)) + record


def _block(content):
    deflate = zlib.compressobj(6, zlib.DEFLATED, -15)
    data = deflate.compress(content) + deflate.flush()
    return (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(data) + 25) + data
            + struct.pack("<II", zlib.crc32(content), len(content)))
