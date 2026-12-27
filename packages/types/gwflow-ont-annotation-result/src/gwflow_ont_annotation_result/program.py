"""Read the integrated callset, and write what one tool says about it. The jobs carry this text in front of their own program, so it uses only the standard library."""

import json
import re
import subprocess
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
ON_EVERY_COPY = "homozygous", "hemizygous", "homozygous_or_hemizygous"


class Refused(Exception):
    pass


def run(main):
    try:
        main(json.loads(sys.argv[1]))
    except Refused as reason:
        print(reason)
        sys.exit(REFUSED)


@contextmanager
def decompressed(path, published=False):
    """The lines of a compressed file as text. A damaged one is an error, and never a shorter file.

    The files of this pipeline are of bgzip, which writes a mark at the end. A published file can be of gzip, which has none.
    """
    with open(path, "rb") as file:
        start = file.read(18)
        file.seek(-min(len(END_MARKER), file.seek(0, 2)), 2)
        if (not published or start[12:14] == b"BC") and file.read() != END_MARKER:
            raise Refused(f"{path} is incomplete: it has no end marker")
    with subprocess.Popen(["bgzip", "--decompress", "--stdout", path], stdout=subprocess.PIPE, text=True, encoding="utf-8", errors="replace") as process:
        yield process.stdout
        for _ in process.stdout:  # A reader that needs only the start must not look like a damaged file.
            pass
    if process.returncode:
        raise Refused(f"{path} cannot be read to its end")


@contextmanager
def compressed(path):
    """Write text through bgzip."""
    with open(path, "wb") as output, subprocess.Popen(["bgzip", "--stdout"], stdin=subprocess.PIPE, stdout=output, text=True) as process:
        yield process.stdin
    if process.returncode:
        raise RuntimeError(f"bgzip could not write {path}")


class Record:
    """One record of the integrated callset, which has one alternative allele."""

    __slots__ = "line", "contig", "position", "id", "ref", "alt", "tier", "_info", "_fields", "_known"

    def __init__(self, line):
        self.line = line
        self.contig, position, self.id, self.ref, self.alt, _, self.tier, self._info, *self._fields = line.rstrip("\n").split("\t")
        self.position, self._known = int(position), None

    @property
    def info(self):
        if self._known is None:
            self._known = dict(item.partition("=")[::2] for item in self._info.split(";"))
        return self._known

    def listed(self, name):
        return [item for item in self.info.get(name, "").split(",") if item and item != "."]

    @property
    def kind(self):
        """Its class: small, structural, or copy_number."""
        return self.info["CLASS"]

    @property
    def written_type(self):
        """The type of a structural or copy-number variant as the callset writes it. None for a small one."""
        return self.info.get("SVTYPE") if self.kind != "small" else None

    @property
    def duplicated(self):
        """For an insertion that is a second copy of the bases beside it: the first and the last of these bases. None for every other record."""
        return [int(place) for place in self.info["DUPLICATED"].split(",")] if "DUPLICATED" in self.info else None

    @property
    def type(self):
        """What a structural or copy-number variant is, such as DEL. None for a small one. An insertion that is a second copy of the bases beside it is a duplication, DUP."""
        return "DUP" if self.written_type and self.duplicated else self.written_type

    @property
    def symbolic(self):
        return not re.fullmatch("[A-Za-z]+", self.alt)

    @property
    def start(self):
        """The base in front of the first one that it changes. That is its position, except for a duplication that is written as an insertion."""
        return self.duplicated[0] - 1 if self.duplicated else self.position

    @property
    def end(self):
        """The last base that it changes. That of an insertion and of a breakend is their place."""
        return self.duplicated[1] if self.duplicated else self.written_end

    @property
    def written_end(self):
        """The same as the callset writes it. That of a duplication that is written as an insertion is its place."""
        if self.written_type in ("INS", "BND"):
            return self.position
        return int(self.info.get("END", self.position + len(self.ref) - 1))

    @property
    def length(self):
        """The bases that change. None for a breakend, and if nobody knows it."""
        if self.type == "BND":
            return None
        if "SVLEN" in self.info:
            return abs(int(self.info["SVLEN"]))
        if self.symbolic:
            return self.end - self.position if self.type != "INS" else None
        return abs(len(self.alt) - len(self.ref)) or len(self.ref)

    @property
    def sample(self):
        """The fields of the sample by their name."""
        return dict(zip(self._fields[0].split(":"), self._fields[1].split(":")))

    @property
    def genotype_for_tools(self):
        """The genotype for a tool that reads one, and whether it is a guess.

        `ZYGOSITY` decides, because GT does not know about deletions. A variant on the only copy is on every copy, and tools expect 1/1 for it. The phase is left out, because a tool can take two
        phase sets for one. If nobody states how many copies have the variant, a tool gets 0/1, the genotype that rules the least out.
        """
        zygosity = self.info["ZYGOSITY"]
        if zygosity in ON_EVERY_COPY:
            return "1/1", False
        if zygosity == "mitochondrial":
            return "0/1", "SHARE" not in self.info
        return "0/1", zygosity != "heterozygous"


def records(path):
    """Every record of a callset, in its order."""
    with decompressed(path) as lines:
        for line in lines:
            if not line.startswith("#"):
                yield Record(line)


class AnnotationResult:
    """What one tool says about the records of a callset.

    Go through the callset once and call `annotated`, `nothing`, `not_given`, or `no_answer` for each record. `write` refuses a result in which the numbers do not add up, because a record would have
    vanished. Use it as a context manager.
    """

    def __init__(self, tool, version, databases=(), limitations=(), reads_genotypes=False):
        self.document = {"schema_version": 1, "tool": tool, "version": version, "databases": [*databases], "reads_genotypes": reads_genotypes, "records": 0, "given": 0, "annotated": 0,
                         "nothing": 0, "left_out": [], "unless_stated": {}, "limitations": [*limitations]}
        self.whole_classes, self.single = Counter(), {}

    def __enter__(self):
        self._file = compressed(f"{self.document['tool']}.jsonl.gz")
        self.output = self._file.__enter__()
        return self

    def __exit__(self, *error):
        return self._file.__exit__(*error)

    def annotated(self, record, **says):
        """`says` has some of `transcripts`, `frequencies`, `clinvar`, and `statements`."""
        self._count("given", "annotated")
        self.output.write(json.dumps({"id": record.id, **says}, separators=(",", ":"), allow_nan=False) + "\n")

    def nothing(self, record):
        self._count("given", "nothing")

    def not_given(self, record, reason, whole_class=False):
        """With `whole_class`, the reason holds for every record of this class, so that millions of records need no list."""
        self._count()
        self._leave_out("not_given", record, reason, whole_class)

    def no_answer(self, record, reason):
        self._count("given")
        self._leave_out("no_answer", record, reason)

    def _count(self, *names):
        for name in ("records", *names):
            self.document[name] += 1

    def _leave_out(self, state, record, reason, whole_class=False):
        if whole_class:
            self.whole_classes[record.kind, reason] += 1
        else:
            self.single.setdefault((state, reason), []).append(record.id)

    def write(self):
        left_out = [{"state": "not_given", "reason": reason, "class": kind, "records": number, "ids": None} for (kind, reason), number in self.whole_classes.items()]
        left_out += [{"state": state, "reason": reason, "class": None, "records": len(names), "ids": names} for (state, reason), names in self.single.items()]
        document = self.document | {"left_out": left_out}
        unanswered = sum(entry["records"] for entry in left_out if entry["state"] == "no_answer")
        if document["given"] != document["annotated"] + document["nothing"] + unanswered or document["records"] != document["given"] + sum(
                entry["records"] for entry in left_out if entry["state"] == "not_given"):
            raise RuntimeError("The numbers of the records do not add up")
        Path(f"{document['tool']}.json").write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")
