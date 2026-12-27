"""Cut the reads around the shown candidates out of the alignment, and write a session for IGV beside them.

Every path in the session is relative, and every file is in the same directory, so the directory still works after somebody copied it. It needs no network.
The programs carry this text behind that of facts.py.
"""

LINE = 60  # The bases in a line of the reference
# What a reviewer needs to judge a variant in the reads of a parent: the copy, the differences from the reference, and the other parts of a split read. Any other tag stays out, because it can say
# which flow cell, time, pore, or barcode a read is from.
TAGS_OF_PARENT = "HP", "PS", "NM", "MD", "SA"


class Places:
    """The places to look at, with the name of each. `flank` bases are shown on both sides, and a longer variant is shown at its two ends."""

    def __init__(self, lengths, flank, whole):
        self.lengths, self.flank, self.whole = lengths, flank, whole
        self.named = {}

    def add(self, name, parts):
        """`parts` has pairs of a contig, a start, and an end, with positions that start at 0. Return the places as IGV reads them, or an empty list if the reference has none of them."""
        found = []
        for contig, start, end in parts:
            if contig not in self.lengths:
                continue
            ends = [(start, end)] if end - start <= self.whole else [(start, start), (end, end)]
            for first, last in ends:
                place = contig, max(first - self.flank, 0), min(last + self.flank, self.lengths[contig])
                if place not in found and place[1] < place[2]:
                    found.append(place)
        self.named[name] = found
        return [f"{contig}:{start + 1}-{end}" for contig, start, end in found]

    def merged(self):
        """Every place once, in the order of the reference. Places that touch each other are one."""
        merged = []
        order = {contig: number for number, contig in enumerate(self.lengths)}
        for contig, start, end in sorted({place for places in self.named.values() for place in places}, key=lambda place: (order[place[0]], *place[1:])):
            if merged and merged[-1][0] == contig and start <= merged[-1][2]:
                merged[-1][2] = max(merged[-1][2], end)
            else:
                merged.append([contig, start, end])
        return merged


def parts_of(entry):
    """The places of a variant: from its start to its end, and the other side of a junction. Of an insertion that is a second copy, the bases that are there twice."""
    first, last = entry["duplicated"] or (entry["position"], entry["end"])
    yield entry["chromosome"], max(first - 1, 0), last
    if entry["mate"]:
        yield entry["mate"]["chromosome"], max(entry["mate"]["position"] - 1, 0), entry["mate"]["position"]


def read_index(path):
    """The length of each contig, and where its bases are in the reference, from the index of samtools faidx."""
    index = {}
    for line in Path(path).read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")
        index[name] = int(length), int(offset), int(bases), int(width)
    return index


def bases(reference, index, contig, start, end):
    """The bases of a place, whatever the length of a line in the reference is."""
    _, offset, in_line, width = index[contig]
    first, last = (offset + position // in_line * width + position % in_line for position in (start, end))
    reference.seek(first)
    return reference.read(last - first).replace(b"\n", b"").replace(b"\r", b"")


def write_reference(index, merged):
    """A reference with every contig in its full length, and with bases only at the shown places. Everything else is N, so the file is small, the positions stay right, and IGV needs no network."""
    known = {}
    for contig, start, end in merged:
        known.setdefault(contig, []).append((start, end))
    with open("reference.fa", "rb") as reference, compressed("reference.fa.gz") as output:
        for contig, (length, *_) in index.items():
            output.write(f">{contig}\n")
            here = 0  # Always the start of a line
            for start, end in lines_of(known.get(contig, []), length):
                write_unknown(output, start - here)
                text = bytearray(b"N" * (end - start))
                for first, last in known[contig]:
                    if start <= first and last <= end:
                        text[first - start:last - start] = bases(reference, index, contig, first, last)
                output.writelines(f"{text[at:at + LINE].decode()}\n" for at in range(0, len(text), LINE))
                here = end
            write_unknown(output, length - here)
    subprocess.run(["samtools", "faidx", "reference.fa.gz"], check=True)


def write_unknown(output, number):
    line = "N" * LINE + "\n"
    lines, rest = divmod(number, LINE)
    for _ in range(lines // 100_000):
        output.write(line * 100_000)
    output.write(line * (lines % 100_000))
    if rest:
        output.write(f"{'N' * rest}\n")


def lines_of(places, length):
    """The places, made longer to whole lines, and joined if they share one."""
    joined = []
    for start, end in places:
        start, end = start // LINE * LINE, min(-(-end // LINE) * LINE, length)
        if joined and start <= joined[-1][1]:
            joined[-1][1] = max(end, joined[-1][1])
        else:
            joined.append([start, end])
    return joined


def cut_reads(source, index, target, bed):
    """The reads at the places, with their haplotype tags. One pass over the index finds them, so the rest of the alignment is not read."""
    subprocess.run(["samtools", "view", "--bam", "--no-PG", "--regions-file", bed, "--customized-index", "--output", target, source, index], check=True)
    subprocess.run(["samtools", "index", "-o", f"{target}.bai", target], check=True)


def cut_reads_of_parent(source, index, target, bed, shown):
    """The same for a parent, without anything in the header or in the tags that can name the sample or a sequencing run of the parent. A parent who may not be shown gets a file without reads,
    because the Task promises the file before anybody knows this."""
    command = ["samtools", "view", "--bam", "--no-PG", "--keep-tag", ",".join(TAGS_OF_PARENT), "--output", "parent.bam"]
    if shown:
        command += ["--regions-file", bed, "--customized-index", source, index]
    else:
        command += ["--header-only", source]
    subprocess.run(command, check=True)
    header = subprocess.run(["samtools", "view", "--header-only", "--no-PG", "parent.bam"], capture_output=True, check=True).stdout.splitlines(keepends=True)
    Path("parent.sam").write_bytes(b"".join(line for line in header if line.startswith((b"@HD", b"@SQ"))))
    with open(target, "wb") as output:
        subprocess.run(["samtools", "reheader", "--no-PG", "parent.sam", "parent.bam"], stdout=output, check=True)
    subprocess.run(["samtools", "index", "-o", f"{target}.bai", target], check=True)


def cut_table(source, target, bed):
    """The records of a compressed and indexed table at the places."""
    with compressed(target) as output:
        subprocess.run(["tabix", "--print-header", "--unique", "--regions", bed, source], stdout=output, check=True)
    subprocess.run(["tabix", "--preset", "vcf", target], check=True)


def write_genes(places):
    """The genes at the shown places, from the annotation of the reference bundle."""
    wanted = {}
    for contig, start, end in places:
        wanted.setdefault(contig, []).append((start, end))
    with decompressed("genes.gff3.gz", published=True) as lines, open("genes.gff3", "w", encoding="utf-8") as output:
        output.write("##gff-version 3\n")
        for line in lines:
            contig, _, rest = line.partition("\t")
            if contig in wanted:
                fields = rest.split("\t", 4)
                start, end = int(fields[2]) - 1, int(fields[3])
                if any(first < end and start < last for first, last in wanted[contig]):
                    output.write(line)


def write_session(tracks, named, merged, mark):
    """The session of IGV. The name of each place starts with a number, because IGV reads a name with markup as HTML."""
    contig, start, end = merged[0]
    session = ET.Element("Session", genome="reference.fa.gz", locus=f"{contig}:{start + 1}-{end}", nextAutoscaleGroup="1", version="8")
    resources = ET.SubElement(session, "Resources")
    for path, kind, name in tracks:
        # No attribute `index`: IGV finds the index beside the file, but looks for a path in this attribute from where it was started.
        ET.SubElement(resources, "Resource", path=path, name=f"{name}. {mark}" if mark else name, type=kind)
    regions = ET.SubElement(session, "Regions")
    for number, (name, places) in enumerate(named.items(), start=1):
        for contig, start, end in places:
            ET.SubElement(regions, "Region", chromosome=contig, start=str(start), end=str(end), description=f"{number} {name}"[:80])
    Path("session.xml").write_text(xml(session), encoding="utf-8")
