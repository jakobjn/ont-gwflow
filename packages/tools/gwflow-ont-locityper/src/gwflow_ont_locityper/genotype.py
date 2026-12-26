"""Find the haplotypes of a pangenome that fit each locus of a sample best. The job carries this text behind that of `ModuleResult`.

Usage: genotype.py REQUEST, where REQUEST is a JSON object. It reads the staged files, and writes result.json, genotypes.json, and versions.json.
"""

import gzip
import re
import subprocess
import sys
import tarfile
import tempfile

LIMITATIONS = [
    "Locityper can only name haplotypes of its panel, which come from public genomes. If the sample has another haplotype, the result is the most similar one.",
    "The result says which long pieces of sequence fit best. It is no variant callset, and single variants can differ from those of the named haplotypes.",
    "If the genome of a sample is itself in the panel, as that of many benchmark samples is, the result looks better than for a patient.",
    "The result says nothing about which copy comes from which parent, and does not use the haplotypes of the reads.",
]
# What Locityper 1.8.2 itself says about a result that is not reliable, in the field `warnings`
WARNINGS = {
    "NoReads": "No read fits this locus.",
    "FewReads": "Too few reads fit this locus to see both copies.",
    "NoProbableGenotype": "No pair of haplotypes in the panel fits the reads clearly better than the others.",
}
TOO_SHORT = "The sequence of this locus is too short for the reads of this sample. Locityper needs a locus of at least half the mean length of the reads, and 400 bases."


def main():
    request = json.loads(sys.argv[1])
    result = ModuleResult("locityper", request["sample"], request["loci"], LIMITATIONS)
    copies = read_copies()
    judged = []
    for locus in request["loci"]:
        if reason := why_not(locus["regions"][0]["chromosome"], copies):
            result.not_assessed(locus["name"], "gate_failed", reason)
        else:
            judged.append(locus["name"])
    genotypes, too_short = genotype(judged, request) if judged else ({}, [])
    for name in judged:
        if name in too_short:
            result.not_assessed(name, "gate_failed", TOO_SHORT)
        elif warnings := genotypes[name].get("warnings"):
            result.not_assessed(name, "gate_failed", " ".join(WARNINGS[warning.partition("(")[0]] for warning in warnings))
        else:
            result.assessed(name, [describe(name, genotypes[name])])
    result.write("result.json")
    Path("genotypes.json").write_text(json.dumps(genotypes, indent=2) + "\n")
    version = subprocess.run(["locityper", "--version"], check=True, capture_output=True, text=True).stdout
    Path("versions.json").write_text(json.dumps({"locityper": re.search(r"locityper v(\S+)", version)[1]}) + "\n")


def read_copies():
    """The number of copies of each chromosome, as far as the karyotype document is sure."""
    document = json.loads(Path("karyotype.json").read_text())
    if document["schema_version"] != 1:
        raise ValueError("The karyotype has a schema version that this Task does not know")
    if document["karyotype"] == "not_confident":
        copies = {row["chromosome"]: None if row["copies"] is None else round(row["copies"]) for row in document["chromosomes"]}
    else:
        copies = {f"chr{number}": 2 for number in range(1, 23)}
        for sign, number in re.findall(r",([+-])([0-9]+)", document["karyotype"]):
            copies[f"chr{number}"] += 1 if sign == "+" else -1
    sexes = document["sex_chromosomes"]
    return copies | {f"chr{name}": None if sexes == "not_confident" else sexes.count(name) for name in "XY"}


def why_not(chromosome, copies):
    number = copies.get(chromosome)
    if number is None:
        return f"The number of copies of {chromosome} is not clear in this sample, and Locityper needs two."
    if number != 2:
        return f"The sample does not have two copies of {chromosome} but {number}, and Locityper is used here for two."
    return None


def genotype(loci, request):
    """What Locityper wrote for each locus, and the loci that are too short for this sample."""
    # The database and the reads of the loci can be large, so they do not stay in the work directory.
    with tempfile.TemporaryDirectory(dir=".") as directory:
        with tarfile.open("database.tar") as archive:
            archive.extractall(directory, filter="data")
        reads = "--alignment", "sample.bam", "sample.bam.bai", "--reference", "genome.fa", "--threads", str(request["cores"])
        run("locityper", "preproc", *reads, "--jf-counts", "counts.jf", "--tech", "ont", "--bg-region", request["background_region"], "--output", f"{directory}/sample")
        log = run("locityper", "genotype", *reads, "--preproc", f"{directory}/sample", "--database", f"{directory}/database", "--subset-loci", *loci,
                  "--seed", str(request["seed"]), "--output", f"{directory}/found")
        # Locityper ends without an error even if it failed at a locus.
        errors = dict(re.findall(r"Error in locus (\S+): (.*)", log))
        too_short = [name for name, error in errors.items() if re.search(r"Contig \S+ is too short", error)]
        genotypes = {}
        for name in loci:
            found = Path(directory, "found/loci", name)
            if (found / "success").exists():
                with gzip.open(found / "res.json.gz", "rt") as file:
                    genotypes[name] = json.load(file)
    if failed := [name for name in loci if name not in genotypes and name not in too_short]:
        Path("failed_loci").write_text(" ".join(failed))
        raise SystemExit("Locityper failed at some loci")
    return genotypes, too_short


def run(*command):
    """Run a command, and return its messages without colors."""
    finished = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(finished.stdout, flush=True)
    finished.check_returncode()
    return re.sub(r"\x1b\[[0-9;]*m", "", finished.stdout)


def describe(name, found):
    haplotypes = found["genotype"].split(",")
    text = f"The reads at {name} fit the haplotype {haplotypes[0]} of the panel best, on both copies."
    if len(set(haplotypes)) > 1:
        text = f"The reads at {name} fit the haplotypes {' and '.join(haplotypes)} of the panel best."
    return ModuleResult.finding("panel_haplotypes", text, haplotypes=haplotypes, probability=found["options"][0]["prob"], quality=found["quality"],
                                reads=found["total_reads"], reads_that_fit_other_haplotypes_better=found.get("unexpl_reads"))


main()
