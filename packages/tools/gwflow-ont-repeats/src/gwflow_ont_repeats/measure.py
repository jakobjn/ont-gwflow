"""Measure chosen repeats with LongTR and STRdust, and compare them with the ranges of STRchive. The job carries this text behind that of `ModuleResult`.

Usage: measure.py REQUEST, where REQUEST is a JSON object. It reads alignment.bam, genome.fa, karyotype.json, and catalogue.json, and writes result.json,
alleles.tsv, strdust.vcf, and longtr.vcf.gz.
"""

import gzip
import math
import re
import subprocess
import sys
from collections import Counter, namedtuple

LONGTR = "/opt/conda/envs/longtr/bin/LongTR"
RANGES = "benign", "intermediate", "pathogenic"
# STRdust 1.7.1 counts a read as one that ends in the repeat if at least this many of its bases are cut off, this near to the repeat.
CUT_OFF = 100
Allele = namedtuple("Allele", "bases sequence")
LIMITATIONS = [
    "The ranges, and what they mean for a disease, are those of the catalogue. The laboratory has to confirm a length with another method before it reports it.",
    "Neither tool knows the length of a copy that is longer than the reads.",
    "A copy that only some of the cells have longer is not looked for.",
]


def main():
    request = json.loads(sys.argv[1])
    entries = {entry["id"]: entry for entry in json.loads(Path("catalogue.json").read_text())}
    repeats = [Repeat(entries[locus["name"]]) for locus in request["loci"]]
    copies, one_copy = read_karyotype()
    found = {"STRdust": run_strdust(repeats, one_copy, request), "LongTR": run_longtr(repeats, one_copy, request)}
    result = ModuleResult("repeats", request["sample"], request["loci"], LIMITATIONS)
    result.measure("catalogue", request["catalogue"])
    rows = [("locus", "tool", "copy", "bases", "units", "units_of_pathogenic_motifs", "ranges")]
    for repeat in repeats:
        calls = {tool: calls[repeat.name] for tool, calls in found.items()}
        reads = Reads(repeat, request["min_mapping_quality"])
        doubts = list(why_unsure(repeat, calls, reads, copies.get(repeat.chromosome), request["min_reads"]))
        judge(result, repeat, calls, reads, doubts, request["catalogue"])
        result.measure("reads_across_" + re.sub("[^a-z0-9]+", "_", repeat.name.lower()), reads.across.total())
        for tool, call in calls.items():
            rows += [(repeat.name, tool, number, *repeat.measured(allele).values()) for number, allele in enumerate(call.alleles, 1)]
    Path("alleles.tsv").write_text("".join("\t".join(",".join(value) if isinstance(value, list) else str(value) for value in row) + "\n" for row in rows))
    result.write("result.json")


def read_karyotype():
    """The number of copies of each chromosome as far as it is clear, and the chromosomes with one copy. chrX and chrY count as one only in a clear XY."""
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
    return copies | {f"chr{name}": sexes.count(name) if known else None for name in "XY"}, ["chrX", "chrY"] if sexes == "XY" else []


class Repeat:
    """An entry of the catalogue."""

    def __init__(self, entry):
        self.entry, self.name, self.gene = entry, entry["id"], entry["gene"]
        self.chromosome, self.start, self.end = entry["chrom"], entry["start_hg38"], entry["stop_hg38"]
        self.unit = entry["motif_len"]
        self.limits = {name: (entry[f"{name}_min"], entry[f"{name}_max"]) for name in RANGES if entry[f"{name}_min"] is not None}
        self.motifs = {kind: entry[f"{kind}_motif_reference_orientation"] for kind in ("reference", "pathogenic", "benign", "unknown")}
        usual = {turned for motif in self.motifs["reference"] for turned in turns(motif)}
        # The reference has another motif than the disease, so the length alone says nothing.
        self.other_motif = not usual & {*self.motifs["pathogenic"]}

    def units(self, bases):
        """The number of whole units, without the part of a unit that the region has in the reference. One wrong base must not change it."""
        return round((bases - (self.end - self.start) % self.unit) / self.unit)

    def units_of(self, kind, allele):
        """How many units of a kind of motif follow each other in an allele. A shorter run could also belong to another motif of this repeat."""
        least = 2 * max(len(motif) for motifs in self.motifs.values() for motif in motifs)
        patterns = [(len(motif), f"(?:{turned.replace('N', '[ACGT]')})+") for motif in self.motifs[kind] for turned in turns(motif)]
        return max((sum(len(run) // length for run in re.findall(pattern, allele.sequence) if len(run) >= least) for length, pattern in patterns), default=0)

    def ranges(self, allele):
        units = self.units(allele.bases)
        return [name for name, (first, last) in self.limits.items() if first <= units <= (last or math.inf)]

    def is_expected(self, allele):
        if self.other_motif:
            harmful = self.units_of("pathogenic", allele) or self.units_of("unknown", allele)
            return not harmful and self.units(allele.bases) < self.limits.get("pathogenic", [math.inf])[0]
        return self.ranges(allele) == ["benign"]

    def measured(self, allele):
        return {"bases": allele.bases, "units": self.units(allele.bases), "units_of_pathogenic_motifs": self.units_of("pathogenic", allele), "ranges": self.ranges(allele)}

    def describe(self, allele):
        """The length of an allele for a reader."""
        units, ranges = self.units(allele.bases), self.ranges(allele)
        where = f"{' and '.join(ranges)} range{'s' * (len(ranges) > 1)}" if ranges else "in none of the ranges"
        if units > (self.limits.get("pathogenic", [0, 0])[1] or math.inf):
            where = "above the pathogenic range"
        if self.other_motif:
            harmful = self.units_of("pathogenic", allele)
            where = f"{harmful or 'none'} of them {' or '.join(self.motifs['pathogenic'])}, {where}"
        return f"{units} ({where})"


def turns(motif):
    """A motif with each of its bases as the first one. They are the same repeat."""
    return [motif[start:] + motif[:start] for start in range(len(motif))]


class Call:
    """What a tool says about a repeat: each allele that it knows, and why it does not know all."""

    def __init__(self, genotype=(), alleles=(), flags=(), reason="has no result here"):
        self.alleles = sorted(alleles, key=lambda allele: allele.bases)
        self.complete = bool(genotype) and "." not in genotype
        self.flags, self.reason = dict(flags), reason


class Reads:
    """How many reads cross a repeat, by phase set and haplotype, and how many end in it."""

    def __init__(self, repeat, min_mapping_quality):
        near = max(0, repeat.start - CUT_OFF), repeat.end + CUT_OFF
        self.across, self.cut_off = Counter(), 0
        for line in run(["samtools", "view", "--exclude-flags", "0xF04", "--min-MQ", str(min_mapping_quality), "alignment.bam",
                         f"{repeat.chromosome}:{near[0] + 1}-{near[1]}"]).splitlines():
            _, _, _, position, _, cigar, *_ = fields = line.split("\t")
            parts = [(int(length), letter) for length, letter in re.findall("([0-9]+)([A-Z=])", cigar)]
            first = int(position) - 1
            last = first + sum(length for length, letter in parts if letter in "MDN=X")
            if any(letter in "SH" and length >= CUT_OFF and near[0] <= place <= near[1] for place, (length, letter) in ((first, parts[0]), (last, parts[-1]))):
                self.cut_off += 1
            elif first <= repeat.start and last >= repeat.end:
                tags = {field[:2]: field[5:] for field in fields[11:]}
                self.across[tags.get("PS"), tags.get("HP")] += 1

    def by_copy(self, copies):
        """The reads of each copy, or None if nobody knows which copy they come from.

        Two haplotypes count only in the phase set of most reads, because the haplotypes of two phase sets have nothing to do with each other.
        """
        if copies == 1:
            return [self.across.total()]
        blocks = Counter()
        for (block, haplotype), number in self.across.items():
            if haplotype:
                blocks[block] += number
        return [self.across[blocks.most_common(1)[0][0], haplotype] for haplotype in "12"] if blocks else None


def run(command, **options):
    return subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, **options).stdout


def run_strdust(repeats, one_copy, request):
    # The option --pathogenic would load the catalogue from the internet.
    write_bed("strdust.bed", repeats, first=0)
    text = run(["STRdust", "--region-file", "strdust.bed", "--support", str(request["min_reads"]), "--mapq", str(request["min_mapping_quality"]), "--alignment-all",
                "--threads", str(request["cores"]), "--sample", request["sample"], "--sorted", *(["--haploid", ",".join(one_copy)] if one_copy else []),
                "genome.fa", "alignment.bam"])
    Path("strdust.vcf").write_text(text)
    needs = f"has no result for each copy, and needs {request['min_reads']} reads of each"
    calls = {name: Call(genotype, [Allele(len(sequence), sequence) for sequence in sequences], flags, needs) for name, genotype, sequences, flags, _ in read_vcf(text)}
    if missing := {repeat.name for repeat in repeats} - calls.keys():
        raise ValueError(f"STRdust says nothing about {', '.join(sorted(missing))}")
    return calls


def run_longtr(repeats, one_copy, request):
    # It takes positions that start at 1.
    write_bed("longtr.bed", repeats, first=1)
    # Its option --phased-bam reads the haplotype without the phase set, so it would mix the copies where two phase sets meet. It is not used.
    longest = max(repeat.end - repeat.start for repeat in repeats)
    run([LONGTR, "--bams", "alignment.bam", "--bam-samps", request["sample"], "--bam-libs", request["sample"], "--fasta", "genome.fa", "--regions", "longtr.bed",
         "--tr-vcf", "longtr.vcf.gz", "--log", "longtr.log", "--min-reads", str(request["min_reads"]), "--min-mapq", str(request["min_mapping_quality"]),
         "--min-mean-qual", str(request["min_base_quality"]), "--max-tr-len", str(max(1000, longest + 1)), *(["--haploid-chrs", ",".join(one_copy)] if one_copy else [])])
    calls = {}
    for name, genotype, sequences, flags, values in read_vcf(gzip.open("longtr.vcf.gz", "rt").read()):
        # The record can begin before the repeat, so only the difference from the reference gives the length.
        changes = [int(change) for change in values.get("GB", "").split("|") if change]
        length = int(flags["END"]) - int(flags["START"]) + 1
        calls[name] = Call(genotype, [Allele(length + change, sequence) for change, sequence in zip(changes, sequences, strict=True)], flags)
    # It leaves a repeat out of its callset without an error. Only its log says why.
    reasons, place = {}, None
    for line in Path("longtr.log").read_text().splitlines():
        if line.startswith("Processing region"):
            place = tuple(line.split()[2:])
        elif re.match("Skipping|Aborting", line):
            reasons[place] = line.strip()
    return {repeat.name: calls.get(repeat.name) or Call(reason=f"left it out ({reasons.get((repeat.chromosome, str(repeat.start), str(repeat.end)), 'no reason given')})")
            for repeat in repeats}


def write_bed(path, repeats, first):
    lines = [(repeat.chromosome, repeat.start + first, repeat.end, ",".join(repeat.motifs["reference"]), repeat.name) for repeat in repeats]
    Path(path).write_text("".join("\t".join(map(str, line)) + "\n" for line in lines))


def read_vcf(text):
    """The name, the genotype, the sequence of each known allele, and the values of each record."""
    for line in text.splitlines():
        if not line.startswith("#"):
            _, _, name, ref, alt, _, _, info, keys, values = line.split("\t")
            values = dict(zip(keys.split(":"), values.split(":")))
            genotype = re.split("[/|]", values["GT"])
            sequences = ["" if sequence.startswith("<") else sequence for sequence in (ref.upper(), *alt.upper().split(","))]
            flags = {key: value for key, _, value in (part.partition("=") for part in info.split(";"))}
            yield name, genotype, [sequences[int(number)] for number in genotype if number != "."], flags, values


def judge(result, repeat, calls, reads, doubts, catalogue):
    if not repeat.limits:
        result.not_assessed(repeat.name, "always", f"{catalogue} has no ranges for the repeat in {repeat.gene}.")
        return
    changed = any(not repeat.is_expected(allele) for call in calls.values() for allele in call.alleles)
    if changed or {"UNSPANNED_EXPANSION", "EXPANSION_OUTLIER"} & calls["STRdust"].flags.keys():
        result.assessed(repeat.name, [describe(repeat, calls, reads, doubts, catalogue)])
    elif doubts:
        result.not_assessed(repeat.name, "gate_failed", " ".join(doubts))
    else:
        result.assessed(repeat.name)


def why_unsure(repeat, calls, reads, copies, min_reads):
    """The reasons why nobody can say that both copies are as expected, even if the alleles look like that."""
    if copies is None:
        yield f"The number of copies of {repeat.chromosome} is not clear in this sample."
    elif copies not in (1, 2):
        yield f"The sample has {copies or 'no'} copies of {repeat.chromosome}, and the tools assume one or two."
    for tool, call in calls.items():
        if not call.complete:
            yield f"{tool} {call.reason}."
    by_copy = reads.by_copy(copies) if copies in (1, 2) else None
    if copies == 2 and by_copy and min(by_copy) < min_reads:
        # STRdust then puts the reads of both haplotypes together, and LongTR does not look at haplotypes. Both can report one copy as two equal ones.
        yield f"{min(by_copy)} reads of one of the two haplotypes cross the repeat, and STRdust needs {min_reads}."
    flags = calls["STRdust"].flags
    every_copy_is_seen = by_copy and min(by_copy) >= min_reads
    if reads.cut_off and not every_copy_is_seen and "UNSPANNED_EXPANSION" not in flags:
        yield f"{count(reads.cut_off, 'read ends', 'reads end')} in the repeat, so a copy can be longer than the reads."
    if "CLUSTERFAILURE" in flags:
        yield "STRdust could not tell the two copies apart."
    if "IMPRECISE_LENGTH" in flags:
        yield "The length differs much between reads of the same copy."


def count(number, one, more):
    return f"{number} {one if number == 1 else more}"


def describe(repeat, calls, reads, doubts, catalogue):
    """The finding of a repeat. Its summary has the lengths of both tools, whether they agree, and the ranges."""
    entry, flags = repeat.entry, calls["STRdust"].flags
    strdust, longtr = ([repeat.ranges(allele) for allele in call.alleles] for call in calls.values())
    agree = all(call.complete for call in calls.values()) and strdust == longtr
    lengths = [f"{tool} finds {' and '.join(map(repeat.describe, call.alleles)) or 'no length'}" for tool, call in calls.items()]
    text = [f"Units of {' or '.join(repeat.motifs['reference'])} in {repeat.gene}: {', and '.join(lengths)}."]
    kind, longer = "repeat_length", None
    if "UNSPANNED_EXPANSION" in flags:
        kind, longer = "longer_than_reads", int(flags["UNSPANNED_LEN"].split(",")[1])
        text.append(f"A copy is longer than the reads, so nobody knows its length. {count(int(flags['UNSPANNED_EXPANSION']), 'read ends', 'reads end')} in it, one after {longer} bases "
                    f"({repeat.units(longer)} units). LongTR leaves such reads out and does not say so.")
    elif repeat.other_motif and any(repeat.units_of("pathogenic", allele) for call in calls.values() for allele in call.alleles):
        kind = "pathogenic_motif"
    if "EXPANSION_OUTLIER" in flags:
        text.append("At least two reads show a repeat of more than twice the longer length.")
    if not agree:
        text.append("The two tools disagree, so a person has to look at the reads.")
    text += doubts
    limits = ", ".join(f"{name} {first} to {last}" if last else f"{name} from {first}" for name, (first, last) in repeat.limits.items())
    text.append(f"The ranges of {catalogue} for {entry['disease']}: {limits}{'' if 'benign' in repeat.limits else ', and no benign range'}. "
                f"Evidence for this disease: {', '.join(entry['evidence']).lower() or 'not stated'}.")
    text.append(f"{count(reads.across.total(), 'read crosses', 'reads cross')} the repeat.")
    return ModuleResult.finding(
        kind, " ".join(text), [(repeat.chromosome, repeat.start, repeat.end)], tools_agree=agree, longer_than=longer, doubts=doubts,
        alleles={tool: [repeat.measured(allele) for allele in call.alleles] for tool, call in calls.items()},
        reads={"across": reads.across.total(), "end_in_repeat": reads.cut_off,
               "by_haplotype": [{"phase_set": block, "haplotype": haplotype, "reads": number} for (block, haplotype), number in sorted(reads.across.items(), key=str)]},
        catalogue={"version": catalogue, "disease": entry["disease"], "inheritance": entry["inheritance"], "evidence": entry["evidence"],
                   "ranges": {name: [*limits] for name, limits in repeat.limits.items()}, "pathogenic_motifs": repeat.motifs["pathogenic"]})


main()
