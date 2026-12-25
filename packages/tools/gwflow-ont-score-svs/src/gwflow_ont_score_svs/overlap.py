"""Compare which bases have another number of copies in a callset and in the truth. The text of events.py comes before this.

The callers of the read depth give the ends of large bins and no bases, so Truvari cannot judge them. Here, only the covered bases count.
"""

SHORTEST = 50  # Shorter variants never add to a large one.
WORD = 21  # Long enough to be rare in the genome, and short enough to survive the differences between two copies.


def main():
    options = json.loads(sys.argv[1])
    genome, confident = Genome("genome.fa"), Regions.read("regions")
    shortest, min_overlap = options["document"]["min_length"], options["min_overlap"]
    reader = Reader("truth", ("PASS", "."), SHORTEST)
    truth = one_for_equal_alleles(changes(reader, "truth.vcf.gz", genome, confident))
    taken = {"truth": reader.taken}
    if "caller" in options:
        calls, taken["calls"] = depth_calls(options["caller"])
    else:
        reader = Reader("calls", options["filters"], SHORTEST)
        calls = changes(reader, "calls.vcf.gz", genome, confident)
        taken["calls"] = reader.taken

    changed = covered_by_type(truth)
    matching = []
    for call in calls:
        matched = changed[call.type].covered(*call.place) >= min_overlap * (call.end - call.start)
        call.result = judge(call, confident, matched)
        if matched:
            matching.append(call)
    called = covered_by_type(matching)
    for event in truth:
        if event.result and called[event.type].covered(*event.place) >= min_overlap * (event.end - event.start):
            event.result = "found"
            best = max((call for call in matching if (call.type, call.chromosome) == (event.type, event.chromosome)), key=lambda call: shared(call, event))
            event.genotype = compared_genotype([event.copies], [best.copies])
    for event in (*truth, *calls):
        if event.length < shortest:
            event.result = ""
    for side, events in (("truth", truth), ("calls", calls)):
        taken[side] |= {"scored": len(events)}
    write_scores(options["document"], taken, [*truth, *calls], ("DEL", "DUP"), confident, options["strata"], refines=False)


def changes(reader, path, genome, confident):
    """The deletions and duplications of a VCF. The truth writes a duplication as the insertion of a copy."""
    found = []
    for event in reader.read(path):
        if event.side == "truth":
            event.result = judge(event, confident, matched=False)  # Where the truth has the insertion decides, and not where the copied bases are.
        if event.type == "INS":
            span = copied_span(event, genome)
            if not span:
                reader.taken["not_a_copy"] += 1
                continue
            event.type, (event.start, event.end) = "DUP", span
        found.append(event)
    return found


def copied_span(event, genome):
    """The bases of the reference beside an insertion that it repeats, or None. At least half of its words must be there."""
    if event.alt is None:
        return None
    inserted = words(event.alt)
    spans = [(event.start, event.start + event.length), (event.start - event.length, event.start)]
    shares = [len(inserted & words(genome.bases(event.chromosome, *span))) / max(len(inserted), 1) for span in spans]
    return spans[shares.index(max(shares))] if max(shares) >= .5 else None


def words(bases):
    return {bases[start:start + WORD].upper() for start in range(len(bases) - WORD + 1)}


def one_for_equal_alleles(events):
    """The truth can have a variant on both copies as two records with one copy each."""
    found = {}
    for event in events:
        first = found.setdefault((event.chromosome, event.start, event.end, event.type), event)
        if first is not event:
            first.copies = min(2, (first.copies or 0) + (event.copies or 0))
    return [*found.values()]


def depth_calls(caller):
    """The merged copy-number variants, or the calls of one caller in the same document."""
    with open("cnvs.json") as stream:
        callset = json.load(stream)
    if callset["schema_version"] != 1:
        fail("the document of the copy-number variants has another schema version")
    if caller in {item["caller"] for item in callset["not_assessed"]}:
        fail(f"{caller} did not run")
    expected = {(region["caller"], region["chromosome"], region["start"], region["end"]): region["expected_copies"] for region in callset["regions"]}
    events = []
    for cnv in callset["cnvs"]:
        calls = [call for call in cnv["calls"] if caller in (None, call["caller"])]
        spans = [(cnv["start"], cnv["end"], calls)] if caller is None else [(call["start"], call["end"], [call]) for call in calls]
        for start, end, estimates in spans:
            name = f"{cnv['chromosome']}:{start}:{cnv['type']}:{end - start}:{len(events) + 1}"
            copies = agreed([changed_copies(cnv, call, expected) for call in estimates])
            events.append(Event("calls", cnv["chromosome"], start, end, cnv["type"], end - start, copies, name, called_as=cnv["id"]))
    return events, Reader("calls", (), SHORTEST).taken | {"records": len(events)}


def agreed(estimates):
    """The estimate of all callers that have one. Callers that contradict each other are never right, so they get 0, which no variant has."""
    different = {copies for copies in estimates if copies is not None}
    if not different:
        return None
    return different.pop() if len(different) == 1 else 0


def changed_copies(cnv, call, expected):
    """How many of two copies changed, as in a genotype. On a chromosome with one copy, its loss is a change of both."""
    normal = next((copies for (caller, chromosome, start, end), copies in expected.items()
                   if (caller, chromosome) == (call["caller"], cnv["chromosome"]) and start <= call["start"] and call["end"] <= end), None)
    if not normal or call["copies"] is None:
        return None
    return abs(round(call["copies"]) - normal) * 2 / normal


def covered_by_type(events):
    return {kind: Regions(sorted((event.chromosome, event.start, event.end) for event in events if event.type == kind)) for kind in ("DEL", "DUP")}


def shared(call, event):
    return min(call.end, event.end) - max(call.start, event.start)


if __name__ == "__main__":
    main()
