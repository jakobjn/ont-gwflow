"""Small databases for the real SvAnna 1.2.1, with invented genes, diseases, and shares. They have the names and formats of the published files."""

import functools
import gzip
import io
import json
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

# SvAnna knows the genome by itself, and names each contig as GenBank does.
ACCESSIONS = {"chr1": "CM000663.2", "chrX": "CM000685.2"}
GENES = [("chr1", 10_000, 20_000, "GENE_A", 101), ("chr1", 40_000, 50_000, "GENE_B", 102), ("chrX", 20_000, 30_000, "GENE_X", 103)]
SEIZURE, HEART, OLD_SEIZURE = "HP:0001250", "HP:0001627", "HP:0009999"
TERMS = {"HP:0000001": ("All", None), "HP:0000005": ("Mode of inheritance", "HP:0000001"), "HP:0000006": ("Autosomal dominant inheritance", "HP:0000005"), "HP:0000118": ("Phenotypic abnormality", "HP:0000001"),
         "HP:0000707": ("Abnormality of the nervous system", "HP:0000118"), SEIZURE: ("Seizure", "HP:0000707"), "HP:0001626": ("Abnormality of the cardiovascular system", "HP:0000118"),
         HEART: ("Abnormal heart morphology", "HP:0001626")}
# Seizures come from GENE_A, and changes of the heart from GENE_B and GENE_X.
DISEASES = [("600001", "An invented disease", 101, SEIZURE), ("600002", "Another invented disease", 102, HEART), ("600003", "A third invented disease", 103, HEART)]
VERSION = "2026-12-09"
JAR = "/opt/conda/envs/svanna/share/svanna-1.2.1-0/svanna-cli.jar"
# The tables as SvAnna's own database 2605 has them. More than a fifth of the alleles have the region of GENE_B deleted.
TABLES = """
CREATE SCHEMA SVANNA;
CREATE TABLE SVANNA.ENHANCERS(ENHANCER_ID INTEGER GENERATED ALWAYS AS IDENTITY NOT NULL, CONTIG INTEGER NOT NULL, START_POS INTEGER NOT NULL, END_POS INTEGER NOT NULL, ENHANCER_SOURCE CHARACTER VARYING(50) NOT NULL,
    NAME CHARACTER VARYING(255) NOT NULL, IS_DEVELOPMENTAL BOOLEAN NOT NULL, TAU DOUBLE PRECISION NOT NULL);
CREATE TABLE SVANNA.ENHANCER_TISSUE_SPECIFICITY(ENHANCER_ID INTEGER NOT NULL, TERM_ID CHARACTER VARYING(50) NOT NULL, TERM_LABEL CHARACTER VARYING(500) NOT NULL, HPO_ID CHARACTER VARYING(50) NOT NULL,
    HPO_LABEL CHARACTER VARYING(500) NOT NULL, SPECIFICITY DOUBLE PRECISION NOT NULL);
CREATE TABLE SVANNA.REPETITIVE_REGIONS(CONTIG INTEGER NOT NULL, START_POS INTEGER NOT NULL, END_POS INTEGER NOT NULL, REPEAT_FAMILY CHARACTER VARYING(50) NOT NULL);
CREATE TABLE SVANNA.POPULATION_VARIANTS(CONTIG INTEGER NOT NULL, START_POS INTEGER NOT NULL, END_POS INTEGER NOT NULL, ID CHARACTER VARYING(200) NOT NULL, VARIANT_TYPE CHARACTER VARYING(20) NOT NULL,
    ORIGIN CHARACTER VARYING(40) NOT NULL, ALLELE_FREQUENCY FLOAT NOT NULL);
CREATE TABLE SVANNA.TAD_BOUNDARY(CONTIG INTEGER NOT NULL, START_POS INTEGER NOT NULL, END_POS INTEGER NOT NULL, MIDPOINT INTEGER NOT NULL, ID CHARACTER VARYING(200) NOT NULL, STABILITY FLOAT NOT NULL);
CREATE TABLE SVANNA.CLINGEN_DOSAGE_ELEMENT(CONTIG INTEGER NOT NULL, START_POS INTEGER NOT NULL, END_POS INTEGER NOT NULL, ID CHARACTER VARYING(200) NOT NULL, DOSAGE_SENSITIVITY CHARACTER VARYING(20) NOT NULL,
    DOSAGE_EVIDENCE CHARACTER VARYING(20) NOT NULL);
INSERT INTO SVANNA.POPULATION_VARIANTS VALUES (1, 39000, 51000, 'invented', 'DEL', 'GNOMAD_SV', 20.5);
"""


@functools.cache
def files(image):
    """The content of each published file by its name in Ontology, and `database`. The database is made with the H2 library of SvAnna itself."""
    return {"database": _database(image), "terms": _terms(), "diseases": _diseases(), "disease_genes": _disease_genes(), "gene_names": _gene_names()}


@functools.cache
def similarity(image):
    """The table of related symptoms that the real SvAnna makes from these files."""
    names = {"terms": "hp.json", "diseases": "phenotype.hpoa", "disease_genes": "mim2gene_medgen", "gene_names": "hgnc_complete_set.txt"}
    with tempfile.TemporaryDirectory(dir="/dev/shm") as work:
        directory = Path(work, "phenotype")
        directory.mkdir()
        for field, name in names.items():
            (directory / name).write_bytes(files(image)[field])
        subprocess.run([*_inside(image, work), "/opt/conda/envs/svanna", "java", "-Xmx512m", "-jar", JAR, "setup-phenotype", "--data-directory", "."], check=True, capture_output=True)
        return (directory / "term-pair-similarity.csv.gz").read_bytes()


def _inside(image, work):
    """The start of a command in the image, without a network. The name of an environment follows."""
    return [shutil.which("apptainer"), "exec", "--net", "--network", "none", "--containall", "--bind", f"{work}:/work", "--pwd", "/work", str(image), "micromamba", "run", "-p"]


def _database(image):
    with tempfile.TemporaryDirectory(dir="/dev/shm") as work:
        Path(work, "tables.sql").write_text(TABLES)
        library = "import sys, zipfile; from pathlib import Path; jar = zipfile.ZipFile(sys.argv[1]); Path('h2.jar').write_bytes(jar.read(next(name for name in jar.namelist() if name.startswith('BOOT-INF/lib/h2-'))))"
        inside = _inside(image, work)
        subprocess.run([*inside, "/opt/conda/envs/runtime", "python", "-Ic", library, JAR], check=True, capture_output=True)
        subprocess.run([*inside, "/opt/conda/envs/svanna", "java", "-Xmx256m", "-cp", "h2.jar", "org.h2.tools.RunScript", "-url", "jdbc:h2:file:/work/svanna_db", "-user", "sa", "-password", "sa",
                        "-script", "tables.sql"], check=True, capture_output=True)
        content = {"svanna_db.mv.db": Path(work, "svanna_db.mv.db").read_bytes(), "gencode.v38.genes.json.gz": gzip.compress(json.dumps([*map(_gene, GENES)]).encode(), mtime=0)}
    return archive(content)


def archive(content):
    output = io.BytesIO()
    with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as members:
        for name, data in content.items():
            members.writestr(name, data)
    return output.getvalue()


def _gene(place):
    contig, start, end, name, number = place
    location = {"gbAccession": ACCESSIONS[contig], "strand": "+", "start": start, "end": end}
    transcript = {"id": {"acc": f"ENST{number}.1", "symbol": f"{name}-201"}, "loc": location, "metadata": {"evidence": "MANUAL_ANNOTATION"},
                  "exons": [{"start": start, "end": start + 2000}, {"start": end - 2000, "end": end}], "cdsCoordinates": {"start": start + 100, "end": end - 100}}
    return {"id": {"acc": f"ENSG{number}.1", "symbol": name, "hgncId": f"HGNC:{number}", "ncbiGeneId": f"NCBIGene:{number}"}, "loc": location, "transcripts": [transcript]}


def _terms():
    """hp.json. An older term has become another name of Seizure, and one is obsolete without a successor."""
    def iri(term):
        return "http://purl.obolibrary.org/obo/" + term.replace(":", "_")

    nodes = [{"id": iri(term), "lbl": label, "type": "CLASS", "meta": {}} for term, (label, _) in TERMS.items()]
    next(node for node in nodes if node["id"] == iri(SEIZURE))["meta"]["basicPropertyValues"] = [{"pred": "http://www.geneontology.org/formats/oboInOwl#hasAlternativeId", "val": OLD_SEIZURE}]
    nodes.append({"id": iri("HP:0009998"), "lbl": "obsolete Something", "type": "CLASS", "meta": {"deprecated": True}})
    edges = [{"sub": iri(term), "pred": "is_a", "obj": iri(parent)} for term, (_, parent) in TERMS.items() if parent]
    version = {"version": f"http://purl.obolibrary.org/obo/hp/releases/{VERSION}/hp.json"}
    return json.dumps({"graphs": [{"id": "http://purl.obolibrary.org/obo/hp.json", "meta": version, "nodes": nodes, "edges": edges}]}).encode()


def _diseases():
    """phenotype.hpoa."""
    columns = "database_id disease_name qualifier hpo_id reference evidence onset frequency sex modifier aspect biocuration".split()
    rows = [[f"OMIM:{number}", name, "", term, "PMID:1", "PCS", "", "1/1", "", "", "P", "HPO:invented[2026-12-01]"] for number, name, _, term in DISEASES]
    head = f"#description: \"HPO annotations for rare diseases [invented]\"\n#version: {VERSION}\n#hpo-version: http://purl.obolibrary.org/obo/hp/releases/{VERSION}/hp.json\n"
    return (head + "".join("\t".join(row) + "\n" for row in [columns, *rows])).encode()


def _disease_genes():
    """mim2gene_medgen."""
    return ("#MIM number\tGeneID\ttype\tSource\tMedGenCUI\tComment\n" + "".join(f"{number}\t{gene}\tphenotype\tGeneMap\tC{number}\t-\n" for number, _, gene, _ in DISEASES)).encode()


def _gene_names():
    """The complete set of HGNC, with the columns that SvAnna and the ranking read."""
    columns = "hgnc_id symbol name locus_group locus_type status location alias_symbol alias_name prev_symbol prev_name gene_group gene_group_id date_approved_reserved date_symbol_changed date_name_changed date_modified entrez_id ensembl_gene_id".split()
    rows = [{"hgnc_id": f"HGNC:{number}", "symbol": name, "name": "invented", "locus_group": "protein-coding gene", "locus_type": "gene with protein product", "status": "Approved", "entrez_id": str(number), "ensembl_gene_id": f"ENSG_{name}"}
            for *_, name, number in GENES]
    return "".join("\t".join(row) + "\n" for row in [columns, *([row.get(column, "") for column in columns] for row in rows)]).encode()
