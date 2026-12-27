"""Write the callset as VEP needs it. The README has the reason for each difference."""

LONG = 10_000  # VEP repeats a sequence for each transcript. A whole L1 element is shorter than this, and of a longer sequence VEP gets only the place.
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def main(options):
    known = with_genes()
    if not known:
        raise Refused("genes.gff3.gz has no transcripts, or they are not in the format of GENCODE")
    more = []
    with compressed("callset.vcf.gz") as output:
        output.write(HEADER)
        for record in records("integrated.vcf.gz"):
            if record.type == "BND":
                for contig, position in places(record, known):
                    contig = name_of_ensembl(contig)
                    # VEP says that a transcript is cut only if there is a mate. One on another contig makes it lose genes, so the mate is at the same place.
                    more.append((contig, position, record.id, f"N[{contig}:{position}[", "SVTYPE=BND"))
            elif record.contig in known:
                output.write(line_for_vep(record))
                if record.duplicated:
                    _, (contig, position) = places(record, known)
                    more.append((name_of_ensembl(contig), position, record.id, "<DUP>", f"SVTYPE=DUP;END={record.end}"))
    with compressed("more.vcf.gz") as output:
        output.write(HEADER)
        output.writelines(f"{contig}\t{position}\t{name}\tN\t{alt}\t.\tPASS\t{info}\n" for contig, position, name, alt, info in sorted(more))


def line_for_vep(record):
    ref, alt, info = record.ref, record.alt, "."
    if record.type:
        # The bases of a second copy are given as an insertion here, because only they tell the reading frame.
        info = f"SVTYPE={record.written_type};END={record.written_end}"  # Without SVLEN, because VEP then spreads an insertion over so many bases of the genome.
        if max(len(ref), len(alt)) > LONG:
            ref, alt = ref[0], f"<{record.written_type}>"
    return "\t".join([name_of_ensembl(record.contig), str(record.position), record.id, ref, alt, ".", "PASS", info]) + "\n"


def name_of_ensembl(contig):
    return "MT" if contig == "chrM" else contig.removeprefix("chr")


run(main)
