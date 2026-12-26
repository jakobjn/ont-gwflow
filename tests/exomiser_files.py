"""The two archives of Exomiser's data under their real names, with invented genes and scores. Only the stand-in of Exomiser can read them."""

import io
import json
import zipfile

SEIZURE, HEART = "HP:0001250", "HP:0001627"
GENES = {"GENE_A": ["chr1", 10_000, 20_000], "GENE_B": ["chr1", 40_000, 50_000], "GENE_C": ["chr1", 81_000, 84_000], "GENE_X": ["chrX", 20_000, 30_000]}
SYMPTOMS = {SEIZURE: {"GENE_A": 0.9, "GENE_B": 0.6, "GENE_X": 0.8}, HEART: {"GENE_B": 0.9}}


def archive(members):
    output = io.BytesIO()
    with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as content:
        for name, text in members.items():
            content.writestr(name, text)
    return output.getvalue()


def genome(release="2512", transcripts=json.dumps(GENES), without=()):
    names = ("genome.mv.db", "variants.mv.db", "clinvar.mv.db", "transcripts_ensembl.ser", "transcripts_refseq.ser", "transcripts_ucsc.ser")
    return archive({f"{release}_hg38/{release}_hg38_{name}": transcripts if name.endswith("ensembl.ser") else "invented" for name in names if name not in without})


def phenotype(release="2512"):
    return archive({f"{release}_phenotype/{release}_phenotype.mv.db": json.dumps(SYMPTOMS), f"{release}_phenotype/rw_string_10.mv": "invented"})
