"""Choose the calls that the graph is asked about, at most a fixed number of regions for the whole sample.

It reads calls.vcf.gz, unresolved.bed.gz, and genome.fa, and writes windows.tsv and metrics.json.
"""

import hashlib

# Which reasons come first when there are more regions than the cap. In a conflict, one of two contradicting calls is wrong. Regions with one
# kind of evidence are mostly structural variants, which are few and large. Most of the rest are small variants of one caller.
ORDER = "conflict", "not_compared", "one_error_mode", "one_caller"
TOGETHER = "conflict", "not_compared"  # In such a region, the graph has to know every call.


def main(max_regions, max_allele_length, min_homopolymer_length):
    genome = pysam.FastaFile("genome.fa")
    with gzip.open("unresolved.bed.gz", "rt") as lines:
        names = next(lines).lstrip("#").rstrip("\n").split("\t")
        regions = [dict(zip(names, line.rstrip("\n").split("\t"), strict=True)) for line in lines]
    if unknown := {region["reason"] for region in regions} - set(ORDER):
        raise Refused(f"The list of regions has a reason that this Task does not know: {', '.join(sorted(unknown))}")
    listed = {name for region in regions for name in region["records"].split(",")}
    calls = {fields[2]: fields for fields in records("calls.vcf.gz") if fields[2] in listed}
    if calls.keys() != listed:
        raise Refused("The callset does not have all calls of the list of regions")

    def reason_against(fields):
        """Why a call cannot be examined."""
        contig, position, _, ref, alt = fields[:5]
        if not re.fullmatch("chr([1-9]|1[0-9]|2[0-2]|X|Y)", contig):
            return "other_contig"
        if not re.fullmatch("[ACGT]+", plain(alt)) or not re.fullmatch("[ACGT]+", plain(ref)):
            return "no_sequence"
        if max(len(ref), len(alt)) > max_allele_length:
            return "too_long"
        allele = Allele.read(genome, contig, position, ref, alt)
        # The reads have the same mistakes in a run of one base, whatever they are aligned to.
        if len(set(allele.unit)) == 1 and len(allele.old) >= min_homopolymer_length:
            return "homopolymer"

    unfit, waiting = [], []
    for region in regions:
        against = {name: reason_against(calls[name]) for name in region["records"].split(",")}
        if region["other"] != ".":
            # The merge gives no sequence of these calls, so nothing can show that the reads do not have them.
            against = dict.fromkeys(against, "similar_call")
        elif region["reason"] in TOGETHER and any(against.values()):
            against = {name: reason or "incomplete_region" for name, reason in against.items()}
        (unfit if all(against.values()) else waiting).append((region, against))
    waiting.sort(key=lambda window: priority(window[0]))
    chosen, above = waiting[:max_regions], waiting[max_regions:]

    rows = []
    for windows, status in ((unfit, None), (chosen, EXAMINE), (above, "above_cap")):
        for region, against in windows:
            for name, reason in against.items():
                contig, position, _, ref = calls[name][:4]
                start = int(position) - 1
                rows.append(Window(contig, start, start + len(ref), name, region["region"], region["reason"], reason or status))
    contigs = {name: number for number, name in enumerate(genome.references)}
    write_table("windows.tsv", Window, sorted(rows, key=lambda row: (contigs[row.contig], *row[1:4])))
    values = {"second_look_regions": len(chosen), "second_look_regions_above_cap": len(above), "second_look_regions_not_examinable": len(unfit)}
    with open("metrics.json", "w") as output:
        json.dump({"schema_version": 1, "metrics": [{"metric": name, "value": value, "reason": None} for name, value in values.items()]}, output, indent=2)


def priority(region):
    """The order of choice. Within a reason, a checksum of the place decides, so that no chromosome comes first, and a new run chooses the same."""
    place = "\t".join(region[name] for name in ("contig", "start", "end", "region"))
    return ORDER.index(region["reason"]), hashlib.sha256(place.encode()).hexdigest()


start(main)
