"""Give Exomiser the variants and the symptoms of one sample, and read the place of each variant in its list."""

import csv
import functools
import zipfile

CONTIGS = {f"chr{name}" for name in (*range(1, 23), "X", "Y", "M")}
GENOME = "genome.mv.db", "variants.mv.db", "clinvar.mv.db", "transcripts_ensembl.ser"
INHERITANCE = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XD": "X-linked dominant", "XR": "X-linked recessive", "MT": "mitochondrial"}
# Without small populations and those with few founders, as in Exomiser's own analysis of a genome
FREQUENCIES = ["UK10K", *(f"GNOMAD_{part}_{population}" for part in "EG" for population in ("AFR", "AMR", "EAS", "NFE", "SAS"))]
HEADER = """##fileformat=VCFv4.2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="Last base">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Change of the length">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
"""
LIMITATIONS = [
    "Exomiser gives a place only to a variant that passes all of its filters: for the frequency, for the way of inheritance, and for how well the gene fits the symptoms. It does not say why a variant has none. "
    "So a variant without a place can still be the cause.",
    "It reads the genotype. A variant on the only copy counts as 1/1. If nobody knows on how many copies a variant is, it counts as 0/1.",
    "It does not know the phase, so it can take two variants on one copy as a pair.",
    "Its genes are those of its own release, and not those of the reference bundle.",
]


def main(options):
    {"prepare": prepare, "collect": collect}[options.pop("step")](**options)


@functools.cache  # It is needed for each of millions of records.
def symptoms():
    return json.loads(Path("referral.json").read_text())["hpo_terms"]


def why_not_given(record):
    """Why Exomiser does not get this record, and whether that holds for its whole class. None if it gets it."""
    if not symptoms():
        return "The referral has no HPO term, and Exomiser orders the genes by the symptoms.", True
    if record.contig not in CONTIGS:
        return "The genes and databases of Exomiser are for chr1 to chr22, chrX, chrY, and chrM.", False
    if record.type == "BND":
        return "Exomiser names no single end of a rearrangement among the variants that it judges.", False
    if record.type == "INS" and record.symbolic and record.length is None:
        return "Exomiser needs the length of an insertion, and nobody knows it.", False
    return None


# Before Exomiser


def prepare(parameters):
    if not symptoms():
        return
    release = unpack("genome.zip", "hg38", GENOME)
    Path("genome.release").write_text(release)
    Path("phenotype.release").write_text(unpack("phenotype.zip", "phenotype"))
    with compressed("given.vcf.gz") as output:
        output.write(HEADER)
        with decompressed("integrated.vcf.gz") as lines:
            for line in lines:
                if line.startswith("##contig"):
                    output.write(line)
                elif not line.startswith("##"):
                    break
        output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n")
        for record in records("integrated.vcf.gz"):
            if not why_not_given(record):
                output.write(as_line(record))
    # JSON is YAML too, and Exomiser reads that.
    Path("analysis.yml").write_text(json.dumps(job(symptoms(), **parameters), indent=2))


def unpack(path, kind, needed=()):
    """The directory of a release from its archive. Of the transcripts, Exomiser reads only those of Ensembl. Return the name of the release."""
    try:
        with zipfile.ZipFile(path) as archive:
            names = [name for name in archive.namelist() if re.match(rf"\w+_{kind}/.", name)]
            if not names:
                raise Refused(f"{path} has no directory with the data of a release")
            directory = names[0].partition("/")[0]
            for name in needed:
                if f"{directory}/{directory}_{name}" not in names:
                    raise Refused(f"{path} has no {directory}_{name}")
            for name in names:
                if name.startswith(f"{directory}/") and not name.endswith(("_refseq.ser", "_ucsc.ser")):
                    archive.extract(name, "data")
    except (zipfile.BadZipFile, EOFError):
        raise Refused(f"{path} is no complete zip archive") from None
    return directory.removesuffix(f"_{kind}")


def as_line(record):
    """A tier of `check` must not remove a variant, so each one has PASS. A symbolic allele has the sign of its length that the format asks for."""
    ref, alt, info = record.ref, record.alt, "."
    if record.duplicated:
        ref, alt = "N", "<DUP>"  # Its place as an insertion says nothing about what is there twice.
    if record.symbolic or record.duplicated:
        length = -record.length if record.type == "DEL" else record.length
        info = f"SVTYPE={record.type};END={record.end};SVLEN={length}"
    genotype, _ = record.genotype_for_tools
    return f"{record.contig}\t{record.start}\t{record.id}\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t{genotype}\n"


def job(terms, dominant_share, homozygous_share, compound_share, mitochondrial_share, min_gene_score, predictors):
    """Exomiser's own analysis of a genome, without the score REMM, which needs another file, and without the filter for the share of the reads, which the callset does not have. It writes shares in percent."""
    modes = {f"{chromosome}_DOMINANT": dominant_share for chromosome in ("AUTOSOMAL", "X")}
    modes |= {f"{chromosome}_RECESSIVE_HOM_ALT": homozygous_share for chromosome in ("AUTOSOMAL", "X")}
    modes |= {f"{chromosome}_RECESSIVE_COMP_HET": compound_share for chromosome in ("AUTOSOMAL", "X")}
    modes["MITOCHONDRIAL"] = mitochondrial_share
    percent = {name: round(100 * share, 10) for name, share in modes.items()}
    steps = [{"hiPhivePrioritiser": {}}, {"priorityScoreFilter": {"priorityType": "HIPHIVE_PRIORITY", "minPriorityScore": min_gene_score}}, {"geneBlacklistFilter": {}}, {"regulatoryFeatureFilter": {}},
             {"frequencyFilter": {"maxFrequency": max(percent.values())}}, {"pathogenicityFilter": {"keepNonPathogenic": False, "target": "NON_CODING"}}, {"inheritanceFilter": {}}, {"omimPrioritiser": {}}]
    analysis = {"genomeAssembly": "hg38", "vcf": "given.vcf.gz", "proband": "sample", "hpoIds": terms, "inheritanceModes": percent, "analysisMode": "PASS_ONLY", "frequencySources": FREQUENCIES,
                "pathogenicitySources": predictors, "steps": steps}
    return {"analysis": analysis, "outputOptions": {"outputContributingVariantsOnly": False, "numGenes": 0, "outputDirectory": "judged", "outputFileName": "result", "outputFormats": ["TSV_VARIANT"]}}


# After Exomiser


def collect():
    version = Path("version.txt").read_text().strip()
    statements = statements_of("judged/result.variants.tsv") if Path("analysis.yml").exists() else {}
    with AnnotationResult("exomiser", version, ["exomiser_hg38", "exomiser_phenotype"], LIMITATIONS, reads_genotypes=True) as result:
        for record in records("integrated.vcf.gz"):
            if reason := why_not_given(record):
                result.not_given(record, *reason)
            elif record.id in statements:
                result.annotated(record, statements=[*statements.pop(record.id).values()])
            else:
                result.nothing(record)
    if statements:
        raise RuntimeError("Exomiser has a record that it was not given")
    result.write()
    Path("versions.json").write_text(json.dumps({"exomiser": version}, indent=2) + "\n")


def statements_of(path):
    """The best place of each variant with each of its genes. A line for each way of inheritance is there, and also lines about variants that did not count for the score of the gene."""
    found = {}
    with open(path, newline="") as lines:
        for row in csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["CONTRIBUTING_VARIANT"] != "1":
                continue
            place, gene = int(row["#RANK"]), row["GENE_SYMBOL"]
            of_variant = found.setdefault(row["VCF_ID"], {})
            if gene in of_variant and of_variant[gene]["value"] <= place:
                continue
            way = INHERITANCE.get(row["MOI"], row["MOI"])
            text = f"Exomiser puts {gene} at place {place} with this variant and {way} inheritance, with the score {row['EXOMISER_GENE_COMBINED_SCORE']}"
            if row["EXOMISER_ACMG_CLASSIFICATION"]:
                text += f". Its own ACMG class is {row['EXOMISER_ACMG_CLASSIFICATION']} ({row['EXOMISER_ACMG_EVIDENCE'] or 'no evidence'})"
            of_variant[gene] = {"name": "place", "gene_name": gene, "value": place, "text": text}
    return found


run(main)
