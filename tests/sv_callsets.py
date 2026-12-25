"""Write callsets in the forms of the four callers."""

import gzip

import synthetic_svs as synthetic


def base(contig, position):
    return synthetic.GENOME[contig][position - 1]


def call(contig, position, name, ref=None, alt=None, status="PASS", genotype="0/1", **info):
    """A record. A missing REF is the base of the reference."""
    info = ";".join(f"{key}={value}" for key, value in info.items()) or "."
    return "\t".join([contig, str(position), name, ref or base(contig, position), alt, "60", status, info, "GT", genotype])


def deletion(contig, position, length, name, **fields):
    end = position + length
    return call(contig, position, name, ref=synthetic.GENOME[contig][position - 1:end], alt=base(contig, position),
                SVTYPE="DEL", SVLEN=-length, END=end, **fields)


def insertion(contig, position, bases, name, **fields):
    return call(contig, position, name, alt=base(contig, position) + bases, SVTYPE="INS", SVLEN=len(bases), END=position, **fields)


def symbolic(contig, position, kind, length, name, **fields):
    return call(contig, position, name, alt=f"<{kind}>", SVTYPE=kind, SVLEN=length, END=position + (0 if kind == "INS" else length), **fields)


def breakend(contig, position, alt, name, **fields):
    """`alt` has the letter t for the base of the reference."""
    return call(contig, position, name, alt=alt.replace("t", base(contig, position)), SVTYPE="BND", **fields)


def vcf(*records, sample="S1"):
    contigs = "".join(f"##contig=<ID={name},length={len(bases)}>\n" for name, bases in synthetic.GENOME.items())
    header = f"##fileformat=VCFv4.2\n{contigs}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    return gzip.compress((header + "".join(f"{record}\n" for record in records)).encode())
