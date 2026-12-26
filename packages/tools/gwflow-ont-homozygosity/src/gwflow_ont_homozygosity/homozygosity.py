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
    "A stretch goes on over short places where the copies seem to differ, because reads of repeated sequence are often aligned to the wrong place. The result counts these places.",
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
    mostly_deleted = 0
    for name, length in lengths.items():
        if reason := why_not(name, copies.get(name), len(sites[name]), request["min_snvs"]):
            result.not_assessed(name, "gate_failed", reason)
            continue
        findings = [describe(name, pieces, deletions[name], length, name in judged, name in request["imprinted_chromosomes"]) for pieces in stretches[name]]
        mostly_deleted += sum(1 for finding in findings if finding["kind"] == "missing_copy")
        result.assessed(name, findings)
    result.measure("stretches_that_are_mostly_deletions", mostly_deleted)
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
    """The long stretches, each as a list of its pieces. BCFtools ends a piece at a few variants that differ, which can be wrong ones."""
    with open("sites.vcf", "w") as file:
        file.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in lengths.items()))
        file.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' + "\t".join([*NAMES, "sample"]) + "\n")
        for name, found in sites.items():
            file.writelines(f"{name}\t{position}\t.\tA\tC\t.\t.\t.\tGT\t{genotype}\n" for position, genotype in found)
    command = ["bcftools", "roh", "--GTs-only", str(request["genotype_error"]), "--AF-dflt", str(request["allele_frequency"]), "--output-type", "r", "sites.vcf"]
    output = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True).stdout
    positions = {name: [position for position, _ in found] for name, found in sites.items()}
    stretches = {name: [] for name in lengths}
    for line in output.splitlines():
        if line.startswith("RG\t"):
            _, _, name, first, last, *_ = line.split("\t")
            inside = positions[name][bisect_left(positions[name], int(first)):bisect_right(positions[name], int(last))]
            for start, end in cut_at_gaps(inside, request["max_gap"]):
                if stretches[name] and start - stretches[name][-1][-1][1] <= request["max_break"]:
                    stretches[name][-1].append((start, end))
                else:
                    stretches[name].append([(start, end)])
    return {name: [pieces for pieces in found if total(pieces) >= request["min_length"]] for name, found in stretches.items()}


def total(pieces):
    return sum(end - start for start, end in pieces)


def cut_at_gaps(positions, max_gap):
    """The start and the end of each group of variants without a gap that is too large."""
    start = previous = positions[0]
    for position in positions[1:]:
        if position - previous > max_gap:
            yield start - 1, previous
            start = position
        previous = position
    yield start - 1, previous


def overlap(pieces, deletions):
    """How many bases of the pieces are in at least one deletion."""
    shared, deletions = 0, sorted(deletions)
    for start, end in pieces:
        for first, last in deletions:
            first, last = max(first, start), min(last, end)
            if first < last:
                shared += last - first
                start = last
    return shared


def describe(name, pieces, deletions, length, checked, imprinted):
    """The finding for one stretch. A deletion looks the same as two equal copies, so the text says how much of the stretch is deleted."""
    start, end, same = pieces[0][0], pieces[-1][1], total(pieces)
    deleted = overlap(pieces, deletions)
    place = f"{start / 1e6:.1f} to {end / 1e6:.1f} Mb"
    size = f"({(end - start) / 1e6:.1f} Mb, {(end - start) / length:.0%} of the chromosome)"
    if deleted > same / 2:
        kind = "missing_copy"
        text = f"{name} shows only one form of each variant from {place} {size}. But deletions cover {deleted / 1e6:.1f} Mb of it, so one copy is probably missing there."
    else:
        kind = "same_copies"
        text = f"Both copies of {name} are the same from {place} {size}."
        if deleted >= 100_000:
            text += f" Deletions cover {deleted / 1e6:.1f} Mb of it, and there is only one copy in a deletion."
        if not checked:
            text += " No copy-number caller judged this chromosome, so one copy could be missing there instead."
    if imprinted:
        text += " The effect of some genes on this chromosome depends on the parent that they come from, which only another test can show."
    return ModuleResult.finding(kind, text, [(name, start, end)], length=end - start, share_of_chromosome=round((end - start) / length, 2), bases_in_deletions=deleted,
                                interruptions=len(pieces) - 1, bases_in_interruptions=end - start - same, checked_for_deletions=checked, imprinted_chromosome=imprinted)


main()
