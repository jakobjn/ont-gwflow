"""What the programs of this package share. gwflow tracks only the command, so the command holds the text of this file and of one program.

They run in the image, in the directory with the files of the job.
"""

import gzip
import json
import re
import subprocess
import sys
from collections import namedtuple

import pysam

END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it
UNREAD = re.compile(r"^\[E::|EOF marker is absent", re.MULTILINE)  # LongPhase succeeds even if it cannot read all of a file. Only messages of HTSlib show that.
NAMES = "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"
Record = namedtuple("Record", "chromosome position name ref alt quality tier info keys values")


class Refused(Exception):
    pass


def read_vcf(path, sample):
    """The header lines of the callset of one sample without the names of the columns, and an iterator of its records."""
    with open(path, "rb") as file:
        file.seek(-len(END_MARKER), 2)
        if file.read() != END_MARKER:
            raise Refused("The callset is incomplete: it has no end marker")
    lines = (line.rstrip("\n") for line in gzip.open(path, "rt"))
    header = []
    for line in lines:
        if line.startswith("#CHROM"):
            if line.split("\t") != [*NAMES, sample]:
                raise Refused("The callset is not of this sample alone")
            return header, (Record(*line.split("\t")) for line in lines)
        header.append(line)
    raise Refused("The callset has no header")


def read_contigs():
    """The length of each contig of the reference, in its order."""
    with open("genome.fa.fai") as lines:
        return {name: int(length) for name, length, *_ in (line.split("\t") for line in lines)}


def write_calls(path, contigs, rows):
    """A callset for LongPhase. It has every contig of the alignment, because LongPhase drops the reads of any other without a message."""
    with open(path, "w") as file:
        file.write("##fileformat=VCFv4.2\n")
        file.writelines(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items())
        file.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">\n'
                   '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
        file.write("\t".join([*NAMES, "sample"]) + "\n")
        for row in rows:
            file.write("\t".join(map(str, row)) + "\n")


def longphase(command, *arguments, **options):
    """Run a command of LongPhase. Its messages can show which chromosomes have variants, and so the sex, so they stay in the work directory."""
    with open(f"{command}.log", "w") as log:
        status = subprocess.run(["longphase", command, *map(str, arguments)], stdout=log, stderr=subprocess.STDOUT, **options).returncode
    check_log(command, status)


def check_log(command, status):
    with open(f"{command}.log", errors="replace") as log:
        if status or UNREAD.search(log.read()):
            raise Refused(f"LongPhase {command} failed, or could not read a whole file. Its messages are in {command}.log in the work directory of this job")


def run(main):
    try:
        main(json.loads(sys.argv[1]))
    except Refused as reason:
        print(reason, file=sys.stderr)
        sys.exit(REFUSED)
