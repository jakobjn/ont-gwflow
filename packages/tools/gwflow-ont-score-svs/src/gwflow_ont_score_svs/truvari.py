"""Compare the structural variants of a callset with the truth, with Truvari. The text of events.py comes before this.

Truvari only says which calls and which variants of the truth belong together. What counts, and where, is decided here, for three reasons.
Truvari leaves out every call that is not inside a single confident region, which hides long false calls. It leaves out other calls without a word,
such as those above 50 kb. And its refinement declares every call of a region true at once.
"""

MOST_BASES = 200_000  # Above this, a call without bases stays without them, so only its place and length are compared.
LONGEST_REFINED = 10_000  # The aligner of the refinement holds all haplotypes of a region at once.
SHORTEST_DIFFERENCE = 5  # Shorter ones are ignored when all bases of a region are compared.


def main():
    options = json.loads(sys.argv[1])
    genome, confident = Genome("genome.fa"), Regions.read("regions")
    shortest = options["document"]["min_length"]
    # A shorter variant of the truth can explain a call that is a little too long.
    readers = [Reader("truth", ("PASS", "."), max(1, int(shortest * options["min_length_similarity"]))),
               Reader("calls", options["filters"], shortest, leave_out_read_depth=True)]
    sides, far = {}, []
    for reader in readers:
        events = [with_bases(event, genome) for event in reader.read(f"{reader.side}.vcf.gz")]
        near = [event for event in events if confident.covered(event.chromosome, event.start - NEAR, event.end + NEAR)]
        reader.taken |= {"far": len(events) - len(near), "scored": len(near)}
        sides[reader.side] = {event.id: event for event in near}
        far += (event for event in events if event.id not in sides[reader.side])
        write_vcf(reader.side, near, genome)
    partners = compare(options)
    refined = refine(sides, partners, confident, options)
    for event in far:
        event.result = judge(event, confident, matched=False)
    for side, events in sides.items():
        for event in events.values():
            event.refined = event.id in refined[side] and event.id not in partners[side]
            event.result = judge(event, confident, event.refined or event.id in partners[side])
            if event.length < shortest:
                event.result = ""
            if event.result == "found":
                event.genotype = "not_compared" if event.refined else genotype(event, sides, partners)
            event.refined &= event.result in ("found", "true")
    write_scores(options["document"], {reader.side: reader.taken for reader in readers}, [*sides["truth"].values(), *sides["calls"].values(), *far],
                 ("DEL", "INS"), confident, options["strata"], refines=True)


def with_bases(event, genome):
    """Fill in the bases of a deletion or a duplication that the caller only names. A duplication becomes the insertion of a copy, as the truth writes it."""
    kind = event.type
    if event.ref is None and kind != "INS" and event.length <= MOST_BASES:
        copied = genome.bases(event.chromosome, event.start - 1, event.end)
        event.ref, event.alt = (copied, copied[0]) if kind == "DEL" else (copied[0], copied)
    if kind == "DUP":
        event.type, event.end = "INS", event.start
    return event


def write_vcf(side, events, genome):
    lines = ["##fileformat=VCFv4.2", *(f"##contig=<ID={name},length={length}>" for name, (length, *_) in genome.contigs.items()),
             '##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=INS,Description="Insertion">',
             *(f'##INFO=<ID={name},Number=1,Type={kind},Description="{name}">' for name, kind in (("SVTYPE", "String"), ("SVLEN", "Integer"), ("END", "Integer"))),
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype. If the caller gave none, one copy is assumed">',
             f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{side}"]
    for event in events:
        ref = event.ref or genome.bases(event.chromosome, event.start - 1, event.start)
        position = event.start + (event.ref is not None and event.ref[0] != event.alt[0])
        length = -event.length if event.type == "DEL" else event.length
        lines.append(f"{event.chromosome}\t{position}\t{event.id}\t{ref}\t{event.alt or f'<{event.type}>'}\t.\tPASS\t"
                     f"SVTYPE={event.type};SVLEN={length};END={event.end if event.ref is None else position - 1 + len(ref)}\tGT\t{event.phase}")
    run("bcftools", "sort", "--output-type", "z", "--write-index=tbi", "--output", f"{side}.sorted.vcf.gz", "-", input="\n".join([*lines, ""]))


def run(*command, **options):
    subprocess.run(list(map(str, command)), check=True, text=True, **options)


def compare(options):
    """The partners of each matched event by its ID, for the truth and the calls."""
    run("truvari", "bench", "--base", "truth.sorted.vcf.gz", "--comp", "calls.sorted.vcf.gz", "--output", "bench", "--reference", "genome.fa",
        "--refdist", options["max_distance"], "--chunksize", max(1000, 2 * options["max_distance"]),
        "--pctsize", options["min_length_similarity"], "--pctseq", options["min_base_similarity"],
        "--sizemin", SHORTEST_DIFFERENCE, "--sizefilt", SHORTEST_DIFFERENCE, "--sizemax", -1, "--pick", "ac")
    names = {}  # The ID of an event by its side and the number that Truvari gives it.
    matches, files = {}, {"truth": "tp-base", "calls": "tp-comp"}
    for number, (side, name) in enumerate(files.items()):
        for record in read_records(f"bench/{name}.vcf.gz"):
            matches[side, record.id] = record.info["MatchId"].split(",")
            names[side, matches[side, record.id][number]] = record.id
    partners = {side: collections.defaultdict(set) for side in files}
    for (side, record), (truth, call) in matches.items():
        truth, call = names.get(("truth", truth)), names.get(("calls", call))
        if truth and call:
            partners["truth"][truth].add(call)
            partners["calls"][call].add(truth)
    if not all(record in partners[side] for side, record in matches):
        fail("Truvari matched a variant without naming its partner")
    return partners


def refine(sides, partners, confident, options):
    """The IDs of the events that match only when all bases of their region are compared, for the truth and the calls.

    Truvari makes the haplotypes of both sides, aligns them, and compares the differences. If no long one is left, it calls everything in the region
    true, also a false call that the alignment split into short pieces. Here, the bases that are left over on a side are charged to its open events, from
    the shortest on, and an event with too many of them stays wrong. An event that is entirely wrong leaves its whole length over, so at least as many
    events stay wrong as there are such events.
    """
    refined = {"truth": set(), "calls": set()}
    longest = Regions(sorted(((event.chromosome, event.start - 1, event.end + 1) for events in sides.values() for event in events.values()
                              if event.length > LONGEST_REFINED or event.ref is None)))
    chosen = []
    with open("bench/candidate.refine.bed") as lines:
        for chromosome, start, end in (line.split() for line in lines if line.strip()):
            span = chromosome, int(start), int(end)
            if confident.covered(*span) and not longest.covered(*span):
                chosen.append(span)
    if not chosen:
        return refined
    with open("chosen.bed", "w") as stream:
        stream.writelines("\t".join(map(str, span)) + "\n" for span in chosen)
    run("truvari", "refine", "--reference", "genome.fa", "--regions", "chosen.bed", "--threads", options["cores"], "--align", "poa", "bench")
    if not os.path.exists("bench/refine.regions.txt"):
        return refined  # No region has something to compare on both sides.
    with open("bench/refine.regions.txt") as lines:
        regions = {(row["chrom"], int(row["start"]), int(row["end"])): Region() for row in csv.DictReader(lines, delimiter="\t") if row["refined"] == "True"}
    spans = sorted(regions)

    def region_of(chromosome, start, end):
        span = spans[max(bisect.bisect_right(spans, (chromosome, start, math.inf)) - 1, 0)]
        return regions[span] if span[0] == chromosome and span[1] <= start and end <= span[2] + 1 else None

    for name in ("tp-base", "tp-comp", "fn", "fp"):
        for record in read_records(f"bench/phab_bench/{name}.vcf.gz"):
            region = region_of(record.chromosome, record.position - 1, record.position - 1 + len(record.ref))
            if region is None:
                fail("the refinement left its regions")
            region.bases[name] += abs(len(record.alt) - len(record.ref))
            if name == "tp-base":
                region.bases["differences"] += abs(float(record.info["SizeDiff"]))
    for side, events in sides.items():
        for event in events.values():
            region = event.id not in partners[side] and region_of(event.chromosome, event.start - 1, event.end)
            if region:
                region.open[side].append(event)
    for region in regions.values():
        if not region.bases["tp-base"]:
            continue  # Nothing matches, or the alignment failed.
        for side, events in region.open.items():
            left_over = region.left_over(side)
            for event in sorted(events, key=lambda event: event.length):
                if left_over <= (1 - options["min_length_similarity"]) * event.length:
                    refined[side].add(event.id)
                else:
                    left_over = max(left_over - event.length, 0)
    return refined


@dataclass
class Region:
    """What the refinement found in one region: the changed bases by result, and the events that had no partner before."""

    bases: collections.Counter = field(default_factory=collections.Counter)
    open: dict = field(default_factory=lambda: {"truth": [], "calls": []})

    def left_over(self, side):
        """The changed bases that only one side has."""
        if side == "truth":
            return self.bases["fn"] + self.bases["differences"]
        # Two equal pieces of the calls can match one piece of the truth that is on both copies.
        return self.bases["fp"] + self.bases["differences"] + max(self.bases["tp-comp"] - self.bases["tp-base"], 0)


Record = collections.namedtuple("Record", "chromosome position id ref alt info")


def read_records(path):
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                chromosome, position, name, ref, alt, _, _, info, *_ = line.split("\t")
                yield Record(chromosome, int(position), name, ref, alt, dict(item.partition("=")[::2] for item in info.split(";")))


def genotype(event, sides, partners):
    """Two different alleles of the truth can match one call on both copies, and one variant on both copies can match two calls."""
    calls = partners["truth"][event.id]
    truth = set().union(*(partners["calls"][call] for call in calls))
    return compared_genotype([sides["truth"][name].copies for name in truth], [sides["calls"][name].copies for name in calls])


if __name__ == "__main__":
    main()
