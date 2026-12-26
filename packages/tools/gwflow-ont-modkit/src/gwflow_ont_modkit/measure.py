"""Measure the methylation of regions for each haplotype with modkit. The job carries this text behind that of `ModuleResult`.

Usage: measure.py REQUEST, where REQUEST is a JSON object. It reads alignment.bam, genome.fa, and karyotype.json, and writes result.json and methylation.tsv.
"""

import re
import subprocess
import sys

COLUMNS = "locus", "phase_set", "haplotype", "reads", "calls", "share_5mc", "share_5hmc", "unsure_calls"
LIMITATIONS = [
    "This module says how much is methylated, and on how many reads. It has no measurements of healthy people, so it does not say what is unusual.",
    "Nobody can see in the reads of one person which copy comes from the mother.",
    "The license of modkit allows its use for research only.",
]


def main():
    request = json.loads(sys.argv[1])
    copies = read_karyotype()
    result = ModuleResult("modkit", request["sample"], request["loci"], LIMITATIONS)
    result.measure("regions", request["regions"])
    haplotypes, has_methylation = extract_reads(request)
    calls, problem = {}, None
    if has_methylation:
        calls = read_calls(request, haplotypes)
        result.measure("least_probability", float(re.search(r"setting threshold ([0-9.]+) .*for base C", Path("extract.log").read_text())[1]),
                       "Calls with a lower probability are unsure, and do not count.")
    elif haplotypes:
        problem = "No read of these regions has methylation."
    rows = [COLUMNS]
    for locus in request["loci"]:
        name, chromosome = locus["name"], locus["regions"][0]["chromosome"]
        groups = calls.get(name, {})
        everything = sum(groups.values(), Calls())
        result.measure("reads_" + re.sub("[^a-z0-9]+", "_", name.lower()), len(everything.reads))
        judge(result, locus, groups, everything, copies.get(chromosome), problem)
        rows += [(name, *group, *numbers.record().values()) for group, numbers in ordered(groups)]
    Path("methylation.tsv").write_text("".join("\t".join("" if value is None else str(value) for value in row) + "\n" for row in rows))
    result.write("result.json")


def read_karyotype():
    """The number of copies of each chromosome, as far as it is clear."""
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
    known = sexes != "not_confident"
    return copies | {f"chr{name}": sexes.count(name) if known else None for name in "XY"}


class Calls:
    """The calls of one group of reads in one region: how many CpGs of the reads have 5mC (m), 5hmC (h), or none (-), and how many calls are unsure."""

    def __init__(self):
        self.reads, self.codes, self.unsure = set(), {"m": 0, "h": 0, "-": 0}, 0

    def add(self, read, code, is_unsure):
        if is_unsure:
            self.unsure += 1
        else:
            self.reads.add(read)
            self.codes[code] += 1

    def __add__(self, other):
        both = Calls()
        both.reads, both.unsure = self.reads | other.reads, self.unsure + other.unsure
        both.codes = {code: number + other.codes[code] for code, number in self.codes.items()}
        return both

    @property
    def total(self):
        return sum(self.codes.values())

    def share(self, code):
        return round(self.codes[code] / self.total, 4) if self.total else None

    def record(self):
        return {"reads": len(self.reads), "calls": self.total, "share_5mc": self.share("m"), "share_5hmc": self.share("h"), "unsure_calls": self.unsure}

    def __str__(self):
        return f"5mC at {self.share('m'):.0%} of {self.total} calls on {len(self.reads)} reads, and 5hmC at {self.share('h'):.0%}"


def extract_reads(request):
    """Write the reads of the regions to regions.bam. Return the phase set and the haplotype of each one, and whether any has methylation.

    samtools stops at a damaged block of the alignment. modkit 0.6.4 would wait for it forever.
    """
    regions = [locus["regions"][0] for locus in request["loci"]]
    Path("regions.bed").write_text("".join(f"{region['chromosome']}\t{region['start']}\t{region['end']}\n" for region in regions))
    # Only the main alignment of a read, so that no call counts twice
    run(["samtools", "view", "--bam", "--use-index", "--target-file", "regions.bed", "--exclude-flags", "0xF04", "--min-MQ", str(request["min_mapping_quality"]),
         "--write-index", "--output", "regions.bam##idx##regions.bam.bai", "alignment.bam"])
    haplotypes, has_methylation = {}, False
    for line in run(["samtools", "view", "regions.bam"], stdout=subprocess.PIPE).stdout.splitlines():
        name, *fields = line.split("\t")
        tags = {field[:2]: field[5:] for field in fields[10:]}
        # The name of a haplotype means something only within its phase set.
        haplotypes[name] = (int(tags["PS"]), int(tags["HP"])) if {"PS", "HP"} <= tags.keys() else (None, None)
        has_methylation = has_methylation or "MM" in tags
    return haplotypes, has_methylation


def read_calls(request, haplotypes):
    """The calls of each group of reads, by the name of the locus."""
    # Not `modkit pileup --phased`, because it splits the reads by HP alone.
    with open("extract.log", "w") as log:
        run(["modkit", "extract", "calls", "regions.bam", "calls.tsv", "--cpg", "--reference", "genome.fa", "--include-bed", "regions.bed", "--threads", str(request["cores"]),
             "--filter-percentile", str(request["unsure_calls"]), "--suppress-progress"], stderr=log)
    places = {}
    for locus in request["loci"]:
        region = locus["regions"][0]
        places.setdefault(region["chromosome"], []).append((region["start"], region["end"], locus["name"]))
    found = {}
    with open("calls.tsv") as lines:
        header = next(lines).rstrip("\n").split("\t")
        for line in lines:
            row = dict(zip(header, line.rstrip("\n").split("\t"), strict=True))
            position = int(row["ref_position"])
            for start, end, name in places[row["chrom"]]:
                if start <= position < end:
                    group = haplotypes[row["read_id"]]
                    found.setdefault(name, {}).setdefault(group, Calls()).add(row["read_id"], row["call_code"], row["fail"] == "true")
    return found


def run(command, **options):
    return subprocess.run(command, check=True, text=True, **options)


def ordered(groups):
    """The groups by phase set and haplotype. The reads without a haplotype come last."""
    return sorted(groups.items(), key=lambda item: (item[0][0] is None, item[0]))


def judge(result, locus, groups, everything, copies, problem):
    """`problem` is why no region can be measured, if so."""
    name, chromosome = locus["name"], locus["regions"][0]["chromosome"]
    if problem:
        reason = problem
    elif copies is None:
        reason = f"The number of copies of {chromosome} is not clear in this sample."
    elif copies not in (1, 2):
        reason = f"The sample has {copies or 'no'} copies of {chromosome}, and only two copies can have haplotypes."
    elif not everything.total:
        reason = "No read with a sure call is in this region."
    elif copies == 2 and not has_both_haplotypes(groups):
        reason = "No phase set has reads of both haplotypes here. The variants near this region may not say which copy a read comes from, or one copy is lost."
    else:
        result.assessed(name, [describe(locus, groups if copies == 2 else {(None, None): everything}, copies)])
        return
    if everything.total:
        reason += f" All reads together have {everything}."
    result.not_assessed(name, "gate_failed", reason)


def has_both_haplotypes(groups):
    present = {group for group, calls in groups.items() if calls.total}
    return any((phase_set, 1) in present and (phase_set, 2) in present for phase_set, _ in present)


def describe(locus, groups, copies):
    """The finding of a region. It states numbers, and does not compare them with anything."""
    present = [(phase_set, haplotype, calls) for (phase_set, haplotype), calls in ordered(groups) if calls.total]
    phase_sets = list(dict.fromkeys(phase_set for phase_set, _, _ in present if phase_set is not None))
    text = []
    if copies == 1:
        text.append(f"The sample has one copy of this chromosome, and the only copy has {present[0][2]}.")
    for phase_set in phase_sets:
        parts = [f"haplotype {haplotype} has {calls}" for this, haplotype, calls in present if this == phase_set]
        text.append(f"In phase set {phase_set}, {'; '.join(parts)}.")
    if copies == 2:
        text += [f"Reads without a haplotype have {calls}." for phase_set, _, calls in present if phase_set is None]
    if len(phase_sets) > 1:
        text.append("Haplotype 1 of one phase set can be haplotype 2 of another.")
    region = locus["regions"][0]
    return ModuleResult.finding("methylation", " ".join(text), [(region["chromosome"], region["start"], region["end"])],
                                haplotypes=[{"phase_set": phase_set, "haplotype": haplotype, **calls.record()} for phase_set, haplotype, calls in present])


main()
