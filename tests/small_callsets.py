"""Write callsets in the forms of DeepVariant, longcallD, and the consensus of the structural variants, for a small invented genome.

Write the callsets of `CONSTRUCTED` and their reference as an example again with

    PYTHONPATH=tests python3 tests/small_callsets.py IMAGE DIRECTORY...
"""

import gzip
import json
import random
import sys
import tempfile
from pathlib import Path

from in_image import in_image

source = random.Random("small variants")


def bases(length):
    return "".join(source.choices("ACGT", k=length))


# chr1 has 20 copies of CAG at 5001 to 5060. No base next to them continues the repeat.
GENOME = {"chr1": bases(4999) + "T" + "CAG" * 20 + "T" + bases(26939), "chr2": bases(3000), "chrX": bases(6000), "chrY": bases(3000)}
PAR = "chrX\t0\t1000\nchrY\t0\t500\n"
# The second region starts inside a deletion of the constructed callset.
REPEATS = "chr1\t5000\t5060\nchr1\t5510\t5600\n"
KARYOTYPES = {sexes: json.dumps({"schema_version": 1, "karyotype": f"46,{sexes}", "sex_chromosomes": sexes, "reason": None, "autosome_depth": 30.0,
                                 "chromosomes": []}) for sexes in ("XX", "XY")}
OTHER = str.maketrans("ACGT", "GTAC")
FORMATS = {"deepvariant": "GT:GQ:DP:AD:VAF:PL", "longcalld": "GT:DP:AD:VAF:GQ:PS"}


def at(contig, position, length=1):
    return GENOME[contig][position - 1:position - 1 + length]


def snv(position, contig="chr1"):
    """The place and the alleles of a change of one base."""
    return contig, position, at(contig, position), at(contig, position).translate(OTHER)


def deletion(position, length, contig="chr1"):
    return contig, position, at(contig, position, length + 1), at(contig, position)


def insertion(position, inserted, contig="chr1"):
    return contig, position, at(contig, position), at(contig, position) + inserted


def small(caller, place, genotype="0/1", status="PASS", quality=50):
    """A record of DeepVariant or longcallD, with 20 reads. The reads of each alternative allele are 10, 7, and 4."""
    contig, position, ref, alt = place
    reads = {1: "10,10", 2: "3,10,7", 3: "0,9,7,4"}[alt.count(",") + 1]
    values = {"GT": genotype, "GQ": "33", "DP": "20", "AD": reads, "VAF": ".", "PL": ".", "PS": "."}
    info = "." if caller == "deepvariant" else f"END={position + len(ref) - 1};CLEAN"
    return "\t".join([contig, str(position), ".", ref, alt, str(quality), status, info, FORMATS[caller],
                      ":".join(values[key] for key in FORMATS[caller].split(":"))])


def sv(name, place, genotype="0/1", kind=None, length=None, **callers):
    """A record of the consensus. The keywords name the call of each caller that supports it."""
    contig, position, ref, alt = place
    longer = len(alt) - len(ref)
    kind = kind or ("INS" if longer > 0 else "DEL")
    length = length or abs(longer)
    info = [f"SVTYPE={kind}"]
    if kind != "BND":
        info += [f"SVLEN={-length if kind == 'DEL' else length}", f"END={position if kind == 'INS' else position + length}"]
    info += [f"{caller.upper()}={call}" for caller, call in callers.items()]
    modes = [mode for mode, found in (("read_signatures", {"sniffles2", "cutesv", "svpg"} & set(callers)), ("phased_consensus", "longcalld" in callers)) if found]
    info += [f"ERROR_MODES={','.join(modes)}", "CALLED_AS=" + kind, "KANPIG=" + ("not_tried" if genotype == "./." else "alternate")]
    return "\t".join([contig, str(position), name, ref, alt, ".", ".", ";".join(info), "GT:GQ:SQ:PS:DP:AD", f"{genotype}:40:50:.:20:9,11"])


def symbolic(position, kind, contig="chr1"):
    return contig, position, at(contig, position), f"<{kind}>"


CONSENSUS_HEADER = "".join(
    f'##INFO=<ID={name},Number={number},Type={kind},Description="{name}">\n' for name, number, kind in (
        ("SVTYPE", 1, "String"), ("SVLEN", 1, "Integer"), ("END", 1, "Integer"), ("SNIFFLES2", ".", "String"), ("CUTESV", ".", "String"),
        ("SVPG", ".", "String"), ("LONGCALLD", ".", "String"), ("ERROR_MODES", ".", "String"), ("CALLED_AS", ".", "String"), ("KANPIG", 1, "String")))
LONGCALLD_HEADER = ('##FILTER=<ID=MOSAIC,Description="Mosaic variant">\n##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
                    '##INFO=<ID=CLEAN,Number=0,Type=Flag,Description="Clean-region variant">\n'
                    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
                    '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of structural variant">\n')
FORMAT_HEADER = "".join(f'##FORMAT=<ID={name},Number={number},Type={kind},Description="{name}">\n' for name, number, kind in (
    ("GT", 1, "String"), ("GQ", 1, "Integer"), ("DP", 1, "Integer"), ("AD", "R", "Integer"), ("VAF", "A", "Float"), ("PL", "G", "Integer"),
    ("PS", 1, "Integer"), ("SQ", 1, "Integer")))


def vcf(*records, header="", sample="S1"):
    contigs = "".join(f"##contig=<ID={name},length={len(sequence)}>\n" for name, sequence in GENOME.items())
    order = list(GENOME)
    records = sorted(records, key=lambda record: (order.index(record.split("\t")[0]), int(record.split("\t")[1])))
    return (f"##fileformat=VCFv4.2\n{contigs}{header}{FORMAT_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
            + "".join(f"{record}\n" for record in records))


def raw_calls(longcalld_sv, consensus=(), too_short=()):
    """The table of the consensus, for the calls of longcallD. `too_short` has the (position, length) of its alleles that support nothing."""
    supports = {}
    for record in consensus:
        fields = record.split("\t")
        info = dict(field.partition("=")[::2] for field in fields[7].split(";"))
        supports[info.get("LONGCALLD")] = fields[2]
    rows = ["caller\tid\tcontig\tposition\ttype\tlength\tfilter\tgenotype\tconsensus\tstatus"]
    for record in longcalld_sv:
        contig, position, _, ref, alts, _, status, _, _, values = record.split("\t")
        for alt in alts.split(","):
            kind, length = "INS" if len(alt) > len(ref) else "DEL", abs(len(alt) - len(ref))
            name = f"{contig}_{position}_{kind}_{length}"
            became = "rejected_by_caller" if status != "PASS" else "too_short" if (int(position), length) in too_short else "supports"
            rows.append("\t".join(["longcalld", name, contig, position, kind, str(length), status, values.split(":")[0], supports.get(name, "."), became]))
    return "".join(f"{row}\n" for row in rows)


def files(deepvariant=(), longcalld=(), longcalld_sv=(), longcalld_mosaic=(), consensus=(), too_short=(), karyotype="XY"):
    """The text of each input file of the merge that is not part of the reference. `compress` gives them their index."""
    return {"deepvariant.vcf": vcf(*deepvariant), "longcalld.vcf": vcf(*longcalld, header=LONGCALLD_HEADER),
            "longcalld_sv.vcf": vcf(*longcalld_sv, header=LONGCALLD_HEADER), "longcalld_mosaic.vcf": vcf(*longcalld_mosaic, header=LONGCALLD_HEADER),
            "consensus.vcf": vcf(*consensus, header=CONSENSUS_HEADER), "raw_calls.tsv": raw_calls(longcalld_sv, consensus, too_short), "karyotype.json": KARYOTYPES[karyotype]}


def compress(image, texts):
    """The content of the files, where a VCF file is compressed, and has its index next to it."""
    with tempfile.TemporaryDirectory() as directory:
        vcfs = [name for name in texts if name.endswith(".vcf")]
        for name, text in texts.items():
            Path(directory, name).write_text(text)
        in_image(image, directory, "for vcf in *.vcf; do bgzip $vcf; tabix -p vcf $vcf.gz; done" if vcfs else "true")
        return {path.name: path.read_bytes() for path in Path(directory).iterdir()}


def reference():
    fasta, index = "", ""
    for name, sequence in GENOME.items():
        fasta += f">{name}\n"
        index += f"{name}\t{len(sequence)}\t{len(fasta)}\t{len(sequence)}\t{len(sequence) + 1}\n"
        fasta += f"{sequence}\n"
    return {"genome.fa": fasta, "genome.fa.fai": index, "par.bed": PAR, "repeats.bed": REPEATS}


# The callsets of one man. What they say together is in the run_local.py of each package that has them as its example.
CONSTRUCTED = {
    "deepvariant": [
        small("deepvariant", snv(500)), small("deepvariant", snv(1000)), small("deepvariant", snv(1500), "0/0", "RefCall"),
        # A genotype that differs, and a call next to it that both have
        small("deepvariant", snv(2000)), small("deepvariant", snv(2040)),
        # Two changes that longcallD wrote as one, and a shorter repeat that it wrote at the other end
        small("deepvariant", snv(2500)), small("deepvariant", snv(2501)), small("deepvariant", deletion(5000, 3)),
        # One event is a little shorter than in the consensus, and the next one is the same
        small("deepvariant", deletion(10001, 49)), small("deepvariant", deletion(11001, 60)),
        small("deepvariant", snv(100, "chr2")), small("deepvariant", snv(2000, "chrX"), "1/1"),
    ],
    "longcalld": [
        small("longcalld", snv(500), "0|1"), small("longcalld", snv(1500), "1|0"), small("longcalld", snv(2000), "1|1"), small("longcalld", snv(2040), "0|1"),
        small("longcalld", ("chr1", 2500, at("chr1", 2500, 2), snv(2500)[3] + snv(2501)[3]), "0|1"),
        small("longcalld", deletion(5057, 3), "0|1"), small("longcalld", snv(2000, "chrX"), "0|1"),
    ],
    "longcalld_sv": [small("longcalld", deletion(12001, 80), "0|1")],
    "longcalld_mosaic": [small("longcalld", snv(4000), "0|1", "MOSAIC")],
    "consensus": [
        sv("sv1", deletion(10000, 52), sniffles2="s1"), sv("sv2", deletion(11001, 60), sniffles2="s2", cutesv="c2"),
        sv("sv3", deletion(12001, 80), sniffles2="s3", longcalld="chr1_12001_DEL_80"), sv("sv4", deletion(14000, 10000), sniffles2="s4", svpg="p4"),
        sv("sv5", symbolic(24500, "DUP"), "./.", "DUP", 1500, cutesv="c5"),
    ],
}


if __name__ == "__main__":
    image, *directories = sys.argv[1:]
    content = compress(image, files(**CONSTRUCTED)) | {name: text.encode() for name, text in reference().items()}
    for directory in directories:
        for name, data in content.items():
            Path(directory, name).write_bytes(data)
