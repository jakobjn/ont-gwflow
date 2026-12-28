"""Check one delivered file in a single pass, for the `validate` command of a pipeline."""

import io
import re
import zlib
from dataclasses import dataclass, field

from gwflow_ont_samples import PUBLIC_RUNS

from .records import BUFFER, AlignedError, HashedFile, ReadSet, UnreadableError, open_reads, read_quality

# The last bytes of a complete file, from the SAM and CRAM 3 specifications.
END_OF_FILE = {
    "uBAM": bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"),
    "uCRAM": bytes.fromhex("0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b"),
}
REFUSED = {
    "POD5": "a POD5 file, which holds raw signal",
    "FAST5": "a FAST5 file, which holds raw signal",
    "FASTQ": "a FASTQ file, which has no methylation tags",
    "SAM": "a SAM text file",
    None: "not in a known format",
}
# Reads that were aligned before can look like those of a sequencer again, for example after `samtools reset`. They may be public reads,
# or lack some of their bases. These programs in the header, and these tags, which only aligners write, give them away.
ALIGNING = re.compile(r"\b(samtools reset|RevertSam|minimap2|winnowmap|ngmlr|dorado aligner|vg giraffe|minigraph)\b")
ALIGNMENT_TAGS = frozenset([b"NM", b"MD", b"AS", b"SA", b"tp", b"cm", b"s1", b"s2", b"de", b"rl"])
# The benchmark names this program in the header of the reads that it downsampled, also of those that never were in an alignment.
BENCHMARK = "gwflow-ont-giab-reset"


@dataclass(frozen=True)
class ReadGroup:
    """One @RG line as MinKNOW and Dorado write it. Absent fields are None."""

    id: str
    sample: str | None
    barcode: str | None
    run_id: str | None
    basecall_model: str | None
    modified_base_model: str | None

    @classmethod
    def from_line(cls, line):
        fields = dict(item.split(":", 1) for item in line.split("\t")[1:] if ":" in item)
        description = dict(item.split("=", 1) for item in fields.get("DS", "").split() if "=" in item)
        return cls(id=fields.get("ID", ""), sample=fields.get("LB"), barcode=fields.get("SM"), run_id=description.get("runid"),
                   basecall_model=description.get("basecall_model"), modified_base_model=description.get("modbase_models"))


@dataclass
class Inspection:
    """What one file holds, and what is wrong with it."""

    problems: list[str] = field(default_factory=list)
    read_groups: list[ReadGroup] = field(default_factory=list)
    records: ReadSet = field(default_factory=ReadSet)
    usable_bases: int = 0  # The bases of the reads that reach the quality cut-off


class Tally:
    """Count reads, and keep one name as an example."""

    def __init__(self):
        self.count, self.example = 0, None

    def add(self, name):
        self.count += 1
        self.example = self.example or name

    def __str__(self):
        example = self.example.decode(errors="replace")
        return f"read {example}" if self.count == 1 else f"{self.count} reads (for example {example})"


def inspect(path, *, format, sha256, names, samtools=None, genome=None, min_read_quality=0):
    """Read a file once from start to end. Without samtools, a uCRAM file is not decoded.

    `names` is a function that takes the name of each read. Only the benchmark can use public reads, and only those of the genome that it names in `genome`.
    """
    found = Inspection()
    report = found.problems.append
    try:
        with io.BufferedReader(HashedFile(path), BUFFER) as stream:
            head = stream.peek()
            actual = format_of(head)
            if actual not in END_OF_FILE:
                report(f"is {REFUSED[actual] if head else 'empty'}. Deliver uBAM or uCRAM files")
                return found
            if actual != format:
                report(f"is a {actual} file, but the manifest says {format}")
            if actual == "uCRAM" and samtools is None:
                return found
            try:
                with open_reads(stream, samtools) as (header, records):
                    _read(header, records, found, names, genome, min_read_quality)
            except AlignedError as error:
                report(f"is an aligned file: {error}. Deliver the unaligned reads that the sequencer wrote")
                return found
            except UnreadableError as error:
                report(f"is damaged or cut off: {error}")
            else:
                if not stream.raw.end.endswith(END_OF_FILE[actual]):
                    report("is cut off: the end-of-file marker is missing")
            while stream.read(BUFFER):  # What a failure left unread still counts for the checksum.
                pass
            if (checksum := stream.raw.sha256.hexdigest()) != sha256:
                report(f"has the SHA-256 checksum {checksum}, but the manifest says {sha256}")
    except OSError as error:
        report(f"cannot be read: {error.strerror}")
    return found


def _read(header, records, found, names, expected, min_read_quality):
    found.read_groups = [ReadGroup.from_line(line) for line in header.splitlines() if line.startswith("@RG\t")]
    # Compare with the tag as the file stores it, to avoid decoding it for every read.
    groups = {b"Z%b\0" % group.id.encode(): group for group in found.read_groups}
    if not groups:
        found.problems.append("has no read groups, so its sample, run, and models are unknown")
    for genome in {PUBLIC_RUNS[group.run_id].genome for group in found.read_groups if group.run_id in PUBLIC_RUNS} - {expected}:
        found.problems.append(f"holds public reads of {genome}, {f'not of {expected}' if expected else 'which only the benchmark uses'}")
    programs = "\n".join(line for line in header.splitlines() if line.startswith("@PG\t"))
    if BENCHMARK in programs:
        found.problems.append("holds reads that the benchmark downsampled")
    program = ALIGNING.search(programs)
    aligned = f"its header names {program[0]}" if program else None
    without_group, without_methylation, without_quality = Tally(), Tally(), Tally()
    for record in records:
        found.records.add(record)
        names(record.name)
        group = groups.get(record.tags.get(b"RG"))
        if group is None:
            without_group.add(record.name)
        elif group.modified_base_model and not (b"MM" in record.tags and b"ML" in record.tags):
            without_methylation.add(record.name)
        if (quality := read_quality(record)) is None:
            without_quality.add(record.name)
        elif quality >= min_read_quality:
            found.usable_bases += record.length
        if not aligned and (left := ALIGNMENT_TAGS & record.tags.keys()):
            aligned = f"read {record.name.decode(errors='replace')} has the tag {min(left).decode()}"
    if aligned:
        found.problems.append(f"holds reads taken from an alignment: {aligned}. Deliver the unaligned reads that the sequencer wrote")
    if groups and without_group.count:
        found.problems.append(f"has no read group in its header for {without_group}")
    if without_methylation.count:
        found.problems.append(f"lacks the methylation tags MM and ML on {without_methylation}, although the read group names "
                              f"a modified-base model. Request the files that the sequencer wrote")
    if without_quality.count:
        found.problems.append(f"lacks the mean Q-score qs:f on {without_quality}. Request the files that the sequencer wrote")


def format_of(head):
    """Recognize a file by its first bytes."""
    if head.startswith(b"\x1f\x8b"):
        try:
            head = zlib.decompressobj(31).decompress(head, 64)
        except zlib.error:
            return None
        if head.startswith(b"BAM\1"):
            return "uBAM"
    for start, format in ((b"CRAM", "uCRAM"), (b"\x8bPOD\r\n\x1a\n", "POD5"), (b"\x89HDF\r\n\x1a\n", "FAST5")):
        if head.startswith(start):
            return format
    if re.match(rb"@(HD|SQ|RG|PG|CO)\t", head):
        return "SAM"
    return "FASTQ" if head.startswith(b"@") else None
