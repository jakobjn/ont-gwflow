"""Find rearrangements with Severus, and compare them with the merged callset. The job carries this text behind that of `ModuleResult`.

Usage: rearrangements.py REQUEST, where REQUEST is a JSON object. It reads alignment.bam, calls.vcf.gz, and repeats.bed, and writes result.json, severus.vcf, and
clusters.tsv.
"""

import gzip
import re
import shutil
import subprocess
import sys

# Severus 1.7 needs this many reads at a junction. Its option --min-support would switch the smallest share of reads off, so this is not a parameter.
MIN_READS = 3
MOST_NAMED = 6  # Junctions in the summary of an event. The details have all of them.
MATE = re.compile(r"([^\[\]]*)([\[\]])(.+):([0-9]+)[\[\]]([^\[\]]*)")
KINDS = {"inversions": "inversion", "translocations": "translocation", "complex": "complex_rearrangement"}
LIMITATIONS = [
    "Every rearrangement here is a call to check, because only the way the reads align can show it. Another method has to confirm it.",
    f"Severus needs {MIN_READS} reads of a junction. It leaves out what is within 10,000 bases of the end of a chromosome.",
    "Everybody has some inversions, and errors of the reference genome look like rearrangements. This module does not say which ones are rare.",
]


def main():
    request = json.loads(sys.argv[1])
    chromosomes = {region["chromosome"] for region in request["loci"][0]["regions"]}
    result = ModuleResult("severus", request["sample"], request["loci"], LIMITATIONS)
    callset = read_callset(request["sample"], chromosomes)
    reason = no_reads(chromosomes) or run_severus(request, result)
    if reason:
        # The file must not look like a callset in which nothing was found.
        Path("severus.vcf").write_text(f"##fileformat=VCFv4.2\n##not_assessed={reason}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        Path("clusters.tsv").write_text(f"#not assessed: {reason}\n")
        for locus in request["loci"]:
            result.not_assessed(locus["name"], "gate_failed", reason)
    else:
        judge(result, callset, chromosomes, request["max_distance"])
    result.write("result.json")


def no_reads(chromosomes):
    """Why there is nothing to judge. Severus crashes on an alignment without reads, and says nothing about a chromosome without them."""
    reads = {line.split("\t")[0]: int(line.split("\t")[2]) for line in run(["samtools", "idxstats", "alignment.bam"], stdout=subprocess.PIPE).stdout.splitlines()}
    if not any(reads.values()):
        return "The alignment has no reads."
    # A woman has no chrY.
    empty = sorted(name for name in chromosomes - {"chrY"} if not reads.get(name))
    return f"The alignment has no reads on {', '.join(empty)}." if empty else None


def run_severus(request, result):
    """Run it on all reads of the sample as if they had no haplotype, which it does not need. Return why its answer says nothing, if so."""
    run(["severus", "--target-bam", "alignment.bam", "--target-sample", request["sample"], "--out-dir", "severus", "--threads", str(request["cores"]), "--vntr-bed", "repeats.bed",
         "--vaf-thr", str(request["min_share"]), "--min-mapq", str(request["min_mapping_quality"]), "--min-sv-size", str(request["min_sv_length"]),
         "--bp-cluster-size", str(request["max_junction_distance"])])
    # The depth of the haplotypes 1 and 2, and that of the reads without one
    depth = re.search(r"Median coverage by PASS reads for .*: ([0-9.]+) / ([0-9.]+) / ([0-9.]+)", Path("severus/severus.log").read_text())
    depth = round(sum(map(float, depth.groups())), 1)
    result.measure("median_depth", depth)
    if depth < MIN_READS:
        return f"Half of the genome has a depth of {depth} or less in the reads that Severus uses, and Severus needs {MIN_READS} reads of a change."
    shutil.copy("severus/all_SVs/severus_all.vcf", "severus.vcf")
    shutil.copy("severus/all_SVs/breakpoint_clusters_list.tsv", "clusters.tsv")
    return None


def run(command, **options):
    return subprocess.run(command, check=True, text=True, **options)


class Junction:
    """Two places that are next to each other in the sample, but not in the reference. `turned` is whether one of the two sides is turned around, `place` the one of the record,
    and `mate` its ALT if it is a breakend.
    """

    def __init__(self, name, place, other, kind, mate, turned, info, tier):
        self.place, self.places, self.kind, self.mate, self.turned, self.info, self.tier = place, sorted([place, other]), kind, mate, turned, info, tier
        self.names = [name]
        self.reads_with = self.reads_without = None
        self.in_callset = []

    @property
    def locus(self):
        """Where an event belongs that consists of this junction only. None if the merged callset judges it."""
        (first, _), (second, _) = self.places
        if first != second:
            return "translocations"
        if self.kind == "INV" or self.turned:
            return "inversions"
        # Severus and other callers write a breakend within a chromosome if they do not know whether it is a deletion, a duplication, or something else.
        return "complex" if self.kind == "BND" else None

    def is_near(self, other, max_distance):
        return all(first == second and abs(here - there) <= max_distance for (first, here), (second, there) in zip(self.places, other.places))

    def __str__(self):
        first, second = (f"{contig}:{position:,}" for contig, position in self.places)
        return f"{first} to {second}" if self.kind in ("INV", "DEL", "DUP") else f"{first} is next to {second}"

    def record(self):
        return {"places": [{"chromosome": contig, "position": position} for contig, position in self.places], "type": self.kind, "turned_around": self.turned,
                "reads_with": self.reads_with, "reads_without": self.reads_without, "in_callset": [described(other) for other in self.in_callset]}

    def variant(self, records):
        """What the integration needs to find it in the callset by these IDs, or to add it if there is none."""
        if self.mate:
            return ModuleResult.variant(*self.place, "N", self.mate, type=self.kind, records=records)
        (contig, start), (_, end) = self.places
        return ModuleResult.variant(contig, max(start, 1), "N", f"<{self.kind}>", type=self.kind, end=max(start, end, 1), records=records)


def described(junction):
    """A record of the merged callset."""
    (contig, position), _ = junction.places
    return {"chromosome": contig, "position": position, "type": junction.kind, "tier": junction.tier, "callers": junction.info["CALLERS"].split(",")}


def read_vcf(lines, chromosomes):
    """The structural variants with two places, both of them in the main chromosomes, and the values of the sample."""
    for line in lines:
        if line.startswith("#") or "SVTYPE=" not in line:
            continue
        contig, position, name, _, alt, _, tier, info, keys, values = line.rstrip("\n").split("\t")
        info = {key: value for key, _, value in (field.partition("=") for field in info.split(";"))}
        kind, mate, position = info["SVTYPE"], MATE.fullmatch(alt), int(position)
        if mate:
            other, turned = (mate[3], int(mate[4])), (mate[2] == "]") == bool(mate[1])
        elif kind in ("INV", "DEL", "DUP"):
            other, turned = (contig, int(info["END"])), kind == "INV"
        else:
            continue
        if {contig, other[0]} <= chromosomes:
            yield Junction(name, (contig, position), other, kind, mate and alt, turned, info, tier), dict(zip(keys.split(":"), values.split(":")))


def read_callset(sample, chromosomes):
    """The structural variants of the merged callset, each junction once."""
    with gzip.open("calls.vcf.gz", "rt") as lines:
        header = next(line for line in lines if line.startswith("#CHROM"))
        if header.rstrip("\n").split("\t")[9:] != [sample]:
            raise ValueError("The callset is of another sample")
        seen = {}
        for junction, _ in read_vcf(lines, chromosomes):
            first = seen.setdefault((junction.kind, junction.turned, *junction.places), junction)
            if first is not junction:
                first.names += junction.names
        return [*seen.values()]


def judge(result, callset, chromosomes, max_distance):
    """One finding for each event of Severus, and for each inversion or translocation that only the merged callset has."""
    complex_clusters = {line.split("\t")[0] for line in Path("clusters.tsv").read_text().splitlines() if line.split("\t")[1:2] == ["complex"]}
    events, rejected, simple = {}, [], 0
    for junction, values in read_vcf(Path("severus.vcf").read_text().splitlines(), chromosomes):
        name, = junction.names
        if junction.kind == "BND" and name.endswith("_2"):
            continue  # The other side of the same junction
        if junction.tier != "PASS":
            rejected.append(junction)
            continue
        cluster = junction.info.get("CLUSTERID")
        if cluster not in complex_clusters and not junction.locus:
            simple += 1
            continue
        junction.reads_with, junction.reads_without = int(values["DV"]), int(values["DR"])
        events.setdefault(cluster if cluster in complex_clusters else name, []).append(junction)
    result.measure("left_to_the_callset", simple)

    findings = {locus: [] for locus in KINDS}
    explained = set()
    for junctions in events.values():
        for junction in junctions:
            junction.in_callset = [other for other in callset if junction.is_near(other, max_distance)]
            explained |= {id(other) for other in junction.in_callset}
        locus = where(junctions)
        findings[locus].append(event_finding(KINDS[locus], junctions))
    for junction in callset:
        if junction.locus and id(junction) not in explained:
            reasons = {other.tier for other in rejected if junction.is_near(other, max_distance)}
            findings[junction.locus].append(callset_finding(KINDS[junction.locus], junction, reasons))
    for locus, found in findings.items():
        result.assessed(locus, found)


def where(junctions):
    """The locus of an event. A balanced translocation has two junctions, and Severus calls that complex too."""
    if len(junctions) == 1 or all(junction.info.get("DETAILED_TYPE") == "Reciprocal_tra" for junction in junctions):
        return junctions[0].locus or "complex"
    return "complex"


def event_finding(kind, junctions):
    named = "; ".join(f"{junction} ({junction.kind}, {junction.reads_with} reads with it, and {junction.reads_without} without it)" for junction in junctions[:MOST_NAMED])
    if len(junctions) > MOST_NAMED:
        named += f"; and {len(junctions) - MOST_NAMED} more"
    text = [f"Severus finds one junction: {named}." if len(junctions) == 1 else f"Severus finds {len(junctions)} junctions that belong together: {named}."]
    known = list({id(other): other for junction in junctions for other in junction.in_callset}.values())
    if known:
        whole = all(junction.in_callset for junction in junctions)
        text.append(f"The merged callset has {'it too' if whole else 'only a part of it'}: {in_words(known)}.")
    else:
        text.append("The merged callset has nothing like it.")
    variants = [junction.variant([name for other in junction.in_callset for name in other.names]) for junction in junctions]
    return finding(kind, text, junctions, variants, ["severus", *callers(known)])


def callset_finding(kind, junction, reasons):
    text = [f"Only the merged callset has this: {junction} ({in_words([junction])}).", "Severus does not report it."]
    if reasons:
        text.append(f"It saw something there, and marked it as {' and '.join(sorted(reasons))}.")
    return finding(kind, text, [junction], [junction.variant(junction.names)], callers([junction]))


def finding(kind, text, junctions, variants, seen_by):
    regions = []
    for junction in junctions:
        (first, start), (second, end) = junction.places
        if junction.kind == "BND":
            # A breakend can have the position 0, which stands for the end of a chromosome.
            regions += [(contig, max(position - 1, 0), max(position, 1)) for contig, position in junction.places]
        else:  # An inversion, a deletion, or a duplication is what is between its places.
            regions.append((first, start, max(end, start + 1)))
    return ModuleResult.finding(kind, " ".join(text), regions, variants, tier="check", seen_by=seen_by, junctions=[junction.record() for junction in junctions])


def callers(junctions):
    return [*dict.fromkeys(caller for junction in junctions for caller in junction.info["CALLERS"].split(","))]


def in_words(records):
    """What the merged callset has, with the callers and the tier of each record."""
    return "; ".join(f"{junction.kind} at {junction.places[0][0]}:{junction.places[0][1]:,}, {junction.tier}, from {' and '.join(callers([junction]))}" for junction in records)


main()
