"""Find whether the samples of a family fit together, and large parts of a chromosome without a copy of one parent. It writes check.json.

A parent gives the child one copy of each chromosome. So where both people have only one allele, the alleles are the same, apart from errors and new variants. This is asked at every single-base
variant that passes in one of the two, if the other one passes too, or is like the reference at a callable place.

The errors are counted in parts of the same length. Errors of the callers are few everywhere, also at a low depth. But a close relative has whole stretches without a common copy, and a stranger the whole genome.
"""

import platform
from statistics import median

ON_EVERY_COPY = "homozygous", "hemizygous", "homozygous_or_hemizygous"
STRUCTURAL_LENGTH = 50
LEFT_OUT = 2  # The chromosomes with the most parts without a common copy do not count, because both copies of a chromosome can be from one parent.
SEVERAL_ALLELES = "+"  # In front of the base of a variant that only some copies have


def main(options):
    contigs = read_contigs("child/calls.vcf.gz")
    people = {role: Person(role) for role in options["samples"]}
    child = people.pop("child")
    pairs = {role: Pair(role, options, child, parent) for role, parent in people.items()}
    for contig, length in contigs.items():
        for person in (child, *people.values()):
            person.read(contig, options["min_genotype_quality"])
        for pair in pairs.values():
            pair.compare(contig, length)
    for person in (child, *people.values()):
        person.close()

    sexes = sexes_fit(people)
    outcomes = [pair.outcome for pair in pairs.values()]
    outcome = "fits"
    if "does_not_fit" in (*outcomes, sexes["outcome"]):
        outcome = "does_not_fit"
    elif "not_checked" in outcomes:
        outcome = "not_checked"
    bgzip = subprocess.check_output(["bgzip", "--version"], text=True).splitlines()[0]
    write_document("versions.json", {"python": platform.python_version(), "bgzip": bgzip})
    write_document("check.json", {
        "schema_version": 1, "family": options["family"], "outcome": outcome, "text": TEXTS[outcome],
        "samples": dict.fromkeys(("child", *PARENTS)) | options["samples"], "pairs": [pair.document() for pair in pairs.values()], "sex_chromosomes": sexes,
        "segments": [segment for pair in pairs.values() for segment in pair.segments] if outcome != "does_not_fit" else []})


TEXTS = {
    "fits": "The samples fit together as the run manifest says.",
    "does_not_fit": "The samples do not fit together as the run manifest says. Look at `pairs` and `sex_chromosomes` for the reason. First exclude a swap or a mixture of samples in the laboratory, "
                    "and an error in the run manifest. This is no verdict about the people. The result of the sample does not show the comparison.",
    "not_checked": "Nobody can tell whether the samples fit together. `pairs` has the reason. The result of the sample shows the comparison, and only says that this check was not possible.",
}


class Person:
    """What one person has at each position of the current contig."""

    def __init__(self, role):
        self.calls, self.callable = ByContig(f"{role}/calls.vcf.gz"), ByContig(f"{role}/callable.bed.gz")
        findings = read_document(f"{role}/findings.json")
        self.copies, self.sexes = copies_of(findings), findings["sex_chromosomes"]

    def read(self, contig, min_quality):
        self.bases = {}  # The base of a variant by its position, or None if nobody can tell the genotype there
        deletions = []
        for fields in self.calls.of(contig):
            position, reference, alternative, info = int(fields[1]), fields[3], fields[4], info_of(fields[7])
            if info["CLASS"] != "small":
                if info.get("SVTYPE") == "DEL":
                    deletions.append((position, int(info["END"])))
                continue
            base = None
            if fields[6] == "PASS" and len(reference) == len(alternative) == 1 and position not in self.bases and int(value_of(fields, "GQ").replace(".", "0")) >= min_quality:
                if info["ZYGOSITY"] in ON_EVERY_COPY:
                    base = alternative
                elif info["ZYGOSITY"] == "heterozygous":
                    base = SEVERAL_ALLELES + alternative
            for changed in range(position, position + len(reference)):
                self.bases[changed] = base
        self.deletions = Places(sorted(deletions))
        self.places = Places((int(fields[1]), int(fields[2])) for fields in self.callable.of(contig))

    def base(self, position):
        """The base of a variant, an empty text if the person is like the reference there, or None if nobody can tell."""
        if position in self.bases:
            return self.bases[position]
        return "" if self.places.contain(position - 1, position) else None

    def close(self):
        self.calls.close()
        self.callable.close()


class Pair:
    """The child and one parent."""

    def __init__(self, role, options, child, parent):
        self.role, self.options, self.child, self.parent = role, options, child, parent
        self.chromosomes, self.segments, self.parts = [], [], {}
        self.equal, self.on_one_copy = 0, 0

    def compare(self, contig, length):
        if not self.gives(contig):
            return
        parts, elsewhere = {}, {}
        child, parent = self.child, self.parent
        for position in sorted(child.bases.keys() | parent.bases.keys()):
            first, second = child.base(position), parent.base(position)
            if first is None or second is None:
                continue
            if first.startswith(SEVERAL_ALLELES):
                self.on_one_copy += 1
                self.equal += first == second
                continue
            if second.startswith(SEVERAL_ALLELES) or parent.deletions.contain(position - 1, position):
                continue
            # Inside of a deletion of the child, the copy of one parent is missing. This is a finding, and no doubt about the family.
            for counts in (parts, elsewhere) if not child.deletions.contain(position - 1, position) else (parts,):
                part = counts.setdefault((position - 1) // self.options["part_length"], [0, 0])
                part[0] += 1
                part[1] += first != second
        if contig in AUTOSOMES:
            informative, not_shared = (sum(part[column] for part in elsewhere.values()) for column in (0, 1))
            self.chromosomes.append({"chromosome": contig, "informative": informative, "not_shared": not_shared})
            if child.copies[contig] == parent.copies[contig] == 2:
                shares = [differs / count for count, differs in elsewhere.values() if count >= self.options["min_informative"]]
                self.parts[contig] = len(shares), sum(share > self.options["max_shared_errors"] for share in shares)
        self.find_segments(contig, length, parts)

    def gives(self, contig):
        """Whether the child has a copy of this chromosome from the parent, so that both can be compared."""
        if contig not in (*AUTOSOMES, "chrX") or not self.child.copies.get(contig) or not self.parent.copies.get(contig):
            return False
        return contig != "chrX" or self.role == "mother" or self.child.sexes == "XX"

    def find_segments(self, contig, length, parts):
        """Find stretches of many parts in which most have too many differences.

        Errors gather in a few parts, such as those beside a centromere. If a copy of the parent is missing, nearly every part has differences.
        """
        size, needed, limit = (self.options[name] for name in ("part_length", "segment_parts", "min_segment_share"))
        usable = [(number, *counts) for number, counts in sorted(parts.items()) if counts[0] >= self.options["min_informative"]]
        shares = [differs / count for _, count, differs in usable]
        found = set()
        for start in range(len(usable) - needed + 1):
            if median(shares[start:start + needed]) >= limit:
                found |= {*range(start, start + needed)}
        for _, run in groupby(sorted(found), key=lambda index, count=iter(range(len(usable))): index - next(count)):
            run = [*run]
            while shares[run[0]] < limit:
                run.pop(0)
            while shares[run[-1]] < limit:
                run.pop()
            start, end = usable[run[0]][0] * size, min((usable[run[-1]][0] + 1) * size, length)
            self.segments.append({
                "chromosome": contig, "start": start, "end": end, "missing": self.role, "kind": self.kind(contig, start, end),
                "informative": sum(usable[index][1] for index in run), "not_shared": sum(usable[index][2] for index in run)})

    def kind(self, contig, start, end):
        """Whether the sample has one copy there, or two from the same parent."""
        if self.child.copies[contig] == 1:
            return "missing_copy"
        inside = [base for position, base in self.child.bases.items() if base and start < position <= end]
        on_one_copy = sum(base.startswith(SEVERAL_ALLELES) for base in inside)
        # Where one copy is left, no variant is on only one of two. A deletion of the wrong length, or one that is not real, can contain some.
        one_copy = on_one_copy * 10 < len(inside) and self.child.deletions.covered(start, end) * 2 >= end - start
        return "missing_copy" if one_copy else "one_parent"

    @property
    def counted_parts(self):
        """All parts and those without a common copy, on all chromosomes except the two with the most of them."""
        chromosomes = sorted((counts for counts in self.parts.values() if counts[0]), key=lambda counts: counts[1] / counts[0])[:-LEFT_OUT]
        return sum(count for count, _ in chromosomes), sum(without for _, without in chromosomes)

    @property
    def share(self):
        parts, without = self.counted_parts
        return without / parts if parts >= self.options["min_parts"] else None

    @property
    def equal_share(self):
        return self.equal / self.on_one_copy if self.on_one_copy >= self.options["min_parts"] * self.options["min_informative"] else None

    def judge(self):
        """The outcome, with the reasons against a fit."""
        share, equal = self.share, self.equal_share
        if equal is not None and equal >= self.options["max_equal_share"]:
            return "does_not_fit", [f"The sample of the child and that of the {self.role} seem to be of the same person, or of identical twins."]
        if share is None:
            return "not_checked", ["Too few parts of the genome have enough variants that can show it."]
        if share >= self.options["does_not_fit_from"]:
            return "does_not_fit", [f"The child and the {self.role} have no copy in common in a large part of the genome."]
        if share > self.options["fits_up_to"]:
            return "not_checked", ["The share is between that of a parent and that of a close relative, such as a brother or a sister."]
        return "fits", []

    @property
    def outcome(self):
        return self.judge()[0]

    def document(self):
        outcome, reasons = self.judge()
        parts, without = self.counted_parts
        return {
            "parent": self.role, "outcome": outcome, "informative": sum(row["informative"] for row in self.chromosomes), "not_shared": sum(row["not_shared"] for row in self.chromosomes),
            "parts": parts, "parts_without_shared_copy": without, "share": rounded(self.share), "fits_up_to": self.options["fits_up_to"], "does_not_fit_from": self.options["does_not_fit_from"],
            "equal_share": rounded(self.equal_share), "equal_limit": self.options["max_equal_share"], "chromosomes": self.chromosomes, "reasons": reasons}


def rounded(share):
    return None if share is None else float(f"{share:.4g}")


def sexes_fit(people):
    """Only chrY says something about the role, because the number of chrX can differ from two in a healthy woman."""
    against = []
    unclear = [role for role, person in people.items() if person.copies.get("chrY") is None]
    if "mother" in people and people["mother"].copies.get("chrY"):
        against.append("The sample of the mother has a chrY.")
    if "father" in people and people["father"].copies.get("chrY") == 0:
        against.append("The sample of the father has no chrY.")
    if against:
        return {"outcome": "does_not_fit", "text": " ".join(against)}
    if unclear:
        return {"outcome": "not_checked", "text": f"The number of copies of chrY is unclear for the {' and the '.join(unclear)}."}
    return {"outcome": "fits", "text": "The sex chromosomes of the parents fit their roles."}


run(main)
