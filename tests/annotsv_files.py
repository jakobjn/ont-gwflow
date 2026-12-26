"""A small directory of annotations in the format of the real one, which AnnotSV 3.5.11 accepts. Its genes and regions are invented."""

import io
import tarfile

GENES = [("1", 10_000, 20_000, "+", "GENE_A"), ("1", 40_000, 50_000, "-", "GENE_B"), ("X", 20_000, 30_000, "+", "GENE_X")]
# Of GENE_A, a single copy is not enough. Many healthy people have only one of GENE_B.
OF_GENES = {
    "ClinGen/20261201_ClinGenAnnotations.tsv": ("HI\tTS", {"GENE_A": "3\t0", "GENE_B": "0\t0"}), "gnomAD/20261201_LOEUF_pLI_annotations.tsv": ("LOEUF_bin\tGnomAD_pLI", {"GENE_A": "0\t1.0", "GENE_B": "9\t0.0"}),
    "DDG2P/20261201_HI.tsv": ("DDD_HI_percent", {"GENE_A": "2", "GENE_B": "90"}), "OMIM/20261201_morbid.tsv": ("OMIM_morbid", {"GENE_A": "yes"}),
    "NCBIandHGNCgeneID/geneSymbol_NCBIandHGNCgeneID.tsv": ("NCBI_gene_ID\tHGNC_gene_ID", {name: f"{number}\tHGNC:{number}" for number, (*_, name) in enumerate(GENES, 1)})}
PATHOGENIC = "1\t11000\t19000\tAn invented disease\tHP:0000001\tClinVar:1\t1:11001-19000\n"
BENIGN = "1\t38000\t52000\tgnomAD-SV\t1:38001-52000\t0.05\n"


def archive(without=()):
    """The compressed directory. AnnotSV needs the files of CHM13 too, although it works on GRCh38."""
    files = {}
    for build in ("GRCh38", "CHM13"):
        for source, letters in (("RefSeq", "NM_"), ("ENSEMBL", "ENST")):
            files[f"Genes/{build}/genes.{source}.sorted.bed"] = "".join(
                f"{contig}\t{start}\t{end}\t{strand}\t{name}\t{letters}{number:06}\t{start + 100}\t{end - 100}\t{start},{end - 2000},\t{start + 2000},{end},\n" for number, (contig, start, end, strand, name) in enumerate(GENES, 1))
            files[f"Genes/{build}/transcript_version.{source}.tsv"] = "".join(f"{letters}{number:06}\t1\n" for number in range(1, len(GENES) + 1))
        for change in ("Loss", "Gain", "Ins", "Inv"):
            files[f"SVincludedInFt/BenignSV/{build}/benign_{change}_SV_{build}.sorted.bed"] = BENIGN
            files[f"FtIncludedInSV/PathogenicSV/{build}/pathogenic_{change}_SV_{build}.sorted.bed"] = PATHOGENIC
    for path, (columns, rows) in OF_GENES.items():
        files[f"Gene-based/{path}"] = f"genes\t{columns}\n" + "".join(f"{name}\t{values}\n" for name, values in rows.items())
    output = io.BytesIO()
    with tarfile.open(fileobj=output, mode="w:gz") as directory:
        for path, text in files.items():
            if path not in without:
                entry = tarfile.TarInfo(f"Annotations_Human/{path}")
                entry.size = len(text.encode())
                directory.addfile(entry, io.BytesIO(text.encode()))
    return output.getvalue()
