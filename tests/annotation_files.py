"""The reference files of the annotation for one small invented genome, in the formats of the real ones. The genes are those of svanna_files, exomiser_files, and annotsv_files."""

import gzip
import random

from svanna_files import HEART, SEIZURE

LENGTHS = {"chr1": 60_000, "chrM": 600}
GENES = [(10_000, 20_000, "GENE_A", 101), (40_000, 50_000, "GENE_B", 102)]
# Each gene has two exons of 2,000 bases, and a protein that is a row of alanines. These are its coding bases in both exons.
CODING = [(100, 2000), (8000, 9898)]
GENES_OF_CALLSET = [("chr1", start, end, name) for start, end, name, _ in GENES]  # For integrated_files.genes
PROTEIN = "ATG" + "GCT" * 1264 + "TAA"


def genome():
    """The sequence of each contig."""
    random_bases = random.Random(1)
    sequences = {contig: random_bases.choices("ACGT", k=length) for contig, length in LENGTHS.items()}
    bases = sequences["chr1"]
    for start, *_ in GENES:
        coding = iter(PROTEIN)
        for first, last in CODING:
            for place in range(start + first, start + last):
                bases[place] = next(coding)
    return {contig: "".join(sequence) for contig, sequence in sequences.items()}


def fasta():
    """The FASTA file and its index."""
    text, index = "", ""
    for contig, sequence in genome().items():
        text += f">{contig}\n"
        index += f"{contig}\t{len(sequence)}\t{len(text)}\t60\t61\n"
        text += "".join(f"{sequence[start:start + 60]}\n" for start in range(0, len(sequence), 60))
    return text, index


def coding_place(gene_start, codon, base):
    """The position in the genome of a base (1 to 3) of a codon in the first exon, both counted from 1."""
    return gene_start + CODING[0][0] + 3 * (codon - 1) + base


def genes_gff3():
    """The genes as GENCODE writes them."""
    lines = ["##gff-version 3"]
    for start, end, name, number in GENES:
        gene, transcript = f"ENSG_{name}.1", f"ENST_{name}.1"
        shared = f"gene_id={gene};gene_type=protein_coding;gene_name={name};level=2;hgnc_id=HGNC:{number}"
        of_transcript = f"{shared};transcript_id={transcript};transcript_type=protein_coding;transcript_name={name}-201;protein_id=ENSP_{name}.1;tag=basic,Ensembl_canonical,MANE_Select"
        lines += [_line("gene", start, end, ".", f"ID={gene};{shared}"), _line("transcript", start, end, ".", f"ID={transcript};Parent={gene};{of_transcript}")]
        lines += [_line("exon", start + first, start + last, ".", f"ID=exon:{transcript}:{exon};Parent={transcript};{of_transcript};exon_number={exon}") for exon, (first, last) in enumerate([(0, 2000), (8000, 10_000)], 1)]
        lines += [_line("CDS", start + first, start + last, phase, f"ID=CDS:{transcript};Parent={transcript};{of_transcript};exon_number={exon}") for exon, (phase, (first, last)) in enumerate(zip((0, 2), CODING, strict=True), 1)]
    return gzip.compress("".join(f"{line}\n" for line in lines).encode(), mtime=0)


def _line(kind, start, end, phase, attributes):
    return "\t".join(["chr1", "HAVANA", kind, str(start + 1), str(end), ".", "+", str(phase), attributes])


def hpo_terms():
    """hp.obo."""
    return "format-version: 1.2\n" + "".join(f"\n[Term]\nid: {term}\nname: {name}\n" for term, name in ((SEIZURE, "Seizure"), (HEART, "Abnormal heart morphology")))


def hpo_genes():
    """phenotype_to_genes.txt."""
    return "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n" + f"{SEIZURE}\tSeizure\t101\tGENE_A\tOMIM:600001\n{HEART}\tAbnormal heart morphology\t102\tGENE_B\tOMIM:600002\n"
