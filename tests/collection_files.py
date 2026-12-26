"""Small collections of variants in the formats of the real files: CoLoRSdb 1.2.0, gnomAD 4.1 and gnomAD-SV 4.1, and ClinVar."""

import gzip

from integrated_files import CONTIGS

FIRST = "chr1", 5, "A", "T"  # Every collection has some record that nobody asks for.


def colors(contig, position, ref, alt, ac, an=2854, hom=0, hemi=0, extra=""):
    info = f"{extra}AF={ac / an:.6g};AC={ac};AN={an};NS={an // 2};AC_Hom={hom};AC_Het={ac - hom - hemi};AC_Hemi={hemi};HWE=1;ExcHet=0.5;nhomalt={hom // 2 + hemi}"
    return [contig, position, ".", ref, alt, ".", ".", info]


def gnomad(contig, position, ref, alt, ac, an, nhomalt=0, tier="PASS", ac_xy=0, non_par=False):
    info = f"AC={ac};AN={an};AF={ac / an if an else 0:.6g};AC_XY={ac_xy};nhomalt={nhomalt}" + (";non_par" if non_par else "")
    return [contig, position, ".", ref, alt, ".", tier, info]


def gnomad_sv(contig, start, end, kind, ac=None, an=126_092, tier="PASS", length=None, copies=None, homalt=0, hemi=None):
    info = f"ALGORITHMS=depth;CHR2={contig};END={end};EVIDENCE=RD;SVLEN={end - start if length is None else length};SVTYPE={kind}"
    if copies:
        info += f";CN_NUMBER={sum(copies)};CN_COUNT={','.join(map(str, copies))};CN_STATUS={','.join(map(str, range(len(copies))))}"
    else:
        info += f";AN={an};AC={ac};AF={ac / an:.6g};N_HOMALT={homalt}" + (f";N_HEMIALT_XY={hemi}" if hemi is not None else "")
    return [contig, start, f"gnomAD-SV_v3_{kind}_{contig}_{start}", "N", f"<{kind}>", 999, tier, info]


def clinvar(contig, position, name, ref, alt, significance, conditions="not_provided", **more):
    info = {"ALLELEID": f"{name}1", "CLNDN": conditions, "CLNREVSTAT": "criteria_provided,_single_submitter", "CLNSIG": significance} | more
    return [contig, position, name, ref, alt, ".", ".", ";".join(f"{key}={value}" for key, value in info.items() if value)]


def database(*rows, contigs=CONTIGS, sample=""):
    lines = ["##fileformat=VCFv4.2\n", *(f"##contig=<ID={name}" + (f",length={length}" if length else "") + ">\n" for name, length in contigs.items()), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"]
    return gzip.compress("".join([*lines, *("\t".join(map(str, row)) + sample + "\n" for row in rows)]).encode())
