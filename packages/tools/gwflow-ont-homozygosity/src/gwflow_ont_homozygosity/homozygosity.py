"""Find long stretches in which both copies of a chromosome are the same. The job carries this text behind that of `ModuleResult`.

Usage: homozygosity.py REQUEST, where REQUEST is a JSON object. It reads calls.vcf.gz, karyotype.json, and cnvs.json, and writes result.json.
"""

import gzip
import re
import subprocess
import sys
from bisect import bisect_left, bisect_right

NAMES = "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"
LIMITATIONS = [
    "This module compares the two copies of a chromosome with each other. Without the parents, it cannot tell from whom a copy comes, or why two copies are the same.",
    "If both copies of a chromosome come from one parent but differ from each other, nothing is seen here. The same is true for a change that only some of the cells have.",
    "Stretches on several chromosomes can also concern the family. The laboratory's policy on secondary findings decides who reads them and what is reported.",
    "chrY is not judged, because it is there once.",
]


def main():
    request = json.loads(sys.argv[1])
    result = ModuleResult("homozygosity", request["sample"], request["loci"], LIMITATIONS)
    lengths = {locus["name"]: locus["regions"][0]["end"] for locus in request["loci"]}
    copies = read_copies()
    cnvs = read("cnvs.json")
    judged = {region["chromosome"] for region in cnvs["regions"] if region["reason"] is None}
    sites, deletions = read_callset(request["sample"], lengths)
    for cnv in cnvs["cnvs"]:
        if cnv["type"] == "DEL" and cnv["chromosome"] in deletions:
            deletions[cnv["chromosome"]].append((cnv["start"], cnv["end"]))
    stretches = find_stretches(sites, lengths, request)
    shortened = 0
    for name, length in lengths.items():
        if reason := why_not(name, copies.get(name), len(sites[name]), request["min_snvs"]):
            result.not_assessed(name, "gate_failed", reason)
            continue
        findings = []
        for start, end in stretches[name]:
            left = [part for part in without(start, end, deletions[name]) if part[1] - part[0] >= request["min_length"]]
            shortened += left != [(start, end)]
            findings += [describe(name, *part, length, name in judged, name in request["imprinted_chromosomes"]) for part in left]
        result.assessed(name, findings)
    result.measure("stretches_shortened_by_deletions", shortened)
    result.write("result.json")


def read(path):
    document = json.loads(Path(path).read_text())
    if document["schema_version"] != 1:
        raise ValueError(f"{path} has a schema version that this Task does not know")
    return document


def read_copies():
    """The number of copies of each chromosome, as far as the karyotype document is sure."""
    document = read("karyotype.json")
    measured = {row["chromosome"]: row["copies"] for row in document["chromosomes"]}
    if document["karyotype"] == "not_confident":
        copies = {name: None if number is None else round(number) for name, number in measured.items()}
    else:
        copies = {f"chr{number}": 2 for number in range(1, 23)}
        for sign, number in re.findall(r",([+-])([0-9]+)", document["karyotype"]):
            copies[f"chr{number}"] += 1 if sign == "+" else -1
    sexes = document["sex_chromosomes"]
    return copies | {"chrX": None if sexes == "not_confident" else sexes.count("X")}


def why_not(name, copies, snvs, min_snvs):
    if copies is None:
        return f"The number of copies of {name} is not clear in this sample."
    if copies < 2:
        return f"The sample has {'one copy' if copies else 'no copy'} of {name}, so there are no two copies to compare."
    if copies > 2:
        return f"The sample has {copies} copies of {name}, and this module can only compare two."
    if snvs < min_snvs:
        return f"Only {snvs} changes of single bases on {name} have enough evidence, and this module needs {min_snvs}."
    return None


def read_callset(sample, lengths):
    """The positions of the SNVs that two kinds of evidence support, with the genotype, and the places of all deletions."""
    sites, deletions = {name: [] for name in lengths}, {name: [] for name in lengths}
    with gzip.open("calls.vcf.gz", "rt") as lines:
        columns = next((line for line in lines if line.startswith("#CHROM")), "").rstrip("\n").split("\t")
        if columns != [*NAMES, sample]:
            raise ValueError("The callset is not of this sample alone")
        for line in lines:
            name, position, _, ref, alt, _, tier, info, _, values = line.rstrip("\n").split("\t")
            if name not in lengths:
                continue
            alleles = sorted(re.split("[/|]", values.split(":")[0]))
            if len(ref) == len(alt) == 1 and tier == "PASS" and alleles in (["0", "1"], ["1", "1"]):
                sites[name].append((int(position), "/".join(alleles)))
            elif "SVTYPE=DEL" in info.split(";") and alleles != ["0", "0"]:
                # A deletion counts whatever its evidence. If it is there, the stretch beside it has one copy.
                deletions[name].append((int(position), int(re.search(r"(?:^|;)END=(\d+)", info)[1])))
    return sites, deletions


def find_stretches(sites, lengths, request):
    """The stretches that BCFtools finds, cut where the variants are too far apart to say anything."""
    with open("sites.vcf", "w") as file:
        file.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in lengths.items()))
        file.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' + "\t".join([*NAMES, "sample"]) + "\n")
        for name, found in sites.items():
            file.writelines(f"{name}\t{position}\t.\tA\tC\t.\t.\t.\tGT\t{genotype}\n" for position, genotype in found)
    command = ["bcftools", "roh", "--GTs-only", str(request["genotype_error"]), "--AF-dflt", str(request["allele_frequency"]), "--output-type", "r", "sites.vcf"]
    output = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True).stdout
    stretches = {name: [] for name in lengths}
    for line in output.splitlines():
        if line.startswith("RG\t"):
            _, _, name, first, last, length, *_ = line.split("\t")
            if int(length) >= request["min_length"]:
                positions = [position for position, _ in sites[name]]
                inside = positions[bisect_left(positions, int(first)):bisect_right(positions, int(last))]
                stretches[name] += cut_at_gaps(inside, request["max_gap"])
    return stretches


def cut_at_gaps(positions, max_gap):
    """The start and the end of each group of variants without a gap that is too large."""
    start = previous = positions[0]
    for position in positions[1:]:
        if position - previous > max_gap:
            yield start - 1, previous
            start = position
        previous = position
    yield start - 1, previous


def without(start, end, deletions):
    """The parts of a stretch that no deletion covers."""
    for first, last in sorted(deletions):
        if first < end and last > start:
            if first > start:
                yield start, first
            start = max(start, last)
    if start < end:
        yield start, end


def describe(name, start, end, length, checked, imprinted):
    text = f"Both copies of {name} are the same from {start / 1e6:.1f} to {end / 1e6:.1f} Mb ({(end - start) / 1e6:.1f} Mb, {(end - start) / length:.0%} of the chromosome)."
    if not checked:
        text += " No copy-number caller judged this chromosome, so one copy could be missing there instead."
    if imprinted:
        text += " The effect of some genes on this chromosome depends on the parent that they come from, which only another test can show."
    return ModuleResult.finding("same_copies", text, [(name, start, end)], length=end - start, share_of_chromosome=round((end - start) / length, 2),
                                checked_for_deletions=checked, imprinted_chromosome=imprinted)


main()
