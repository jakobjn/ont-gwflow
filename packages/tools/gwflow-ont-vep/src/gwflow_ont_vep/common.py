"""What both programs need to know about the records that VEP gets."""

MATE = re.compile(r"[\[\]](.+):(\d+)[\[\]]")


def with_genes():
    """The contigs that have a gene."""
    return {*Path("contigs.txt").read_text().split()}


def places(record, known):
    """The places of a record on contigs with genes: its own, that of the mate of a breakend, and the bases of which an insertion is a second copy."""
    found = [(record.contig, record.position)]
    if record.duplicated:
        found.append((record.contig, max(record.start, 1)))
    if record.type == "BND" and (mate := MATE.search(record.alt)):
        found.append((mate[1], int(mate[2])))
    return [place for place in found if place[0] in known]


