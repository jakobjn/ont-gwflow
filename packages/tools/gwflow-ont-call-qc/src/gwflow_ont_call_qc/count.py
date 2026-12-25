"""Count the calls of one sample, and compare them with each other. The Task carries this text in its command, so it uses only the standard library.

Usage: count.py PARAMETERS, where PARAMETERS is a JSON object. It reads the callsets, karyotype.json, genome.fa.fai, and par.bed, if there
is one. Every file is read once from its start to its end, because the gVCF file of a human genome has more than 100 million records.
"""

import json
import platform
import re
import subprocess
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

AUTOSOMES = {f"chr{number}" for number in range(1, 23)}
WHERE = "on chr1 to chr22"
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
SV_TYPES = {"DEL": "sv_deletions", "INS": "sv_insertions", "DUP": "sv_duplications", "INV": "sv_inversions", "BND": "sv_breakends"}


def main():
    parameters = json.loads(sys.argv[1])
    needed = parameters["min_snvs_for_ratios"]
    karyotype = json.loads(Path("karyotype.json").read_text())
    autosomes = AUTOSOMES & {line.split("\t")[0] for line in Path("genome.fa.fai").read_text().splitlines()}
    par = Path("par.bed")
    shared = regions(par, "chrX") if par.exists() else None

    called = count_small("deepvariant.vcf.gz")
    diploid = count_small("longcalld.vcf.gz", shared)
    metrics = {name: called[name] for name in ("snvs", "small_insertions", "small_deletions")}
    metrics["autosomes_without_snvs"] = without_snvs(called, autosomes)
    metrics["ti_tv_ratio"] = ratio(called, "transitions", "transversions", needed, "There is no transversion to compare with.")
    metrics["het_hom_ratio"] = ratio(called, "het", "hom", needed, "There is no homozygous SNV to compare with.")
    metrics["callable_fraction"] = callable_fraction("deepvariant.g.vcf.gz", parameters["min_callable_genotype_quality"])
    metrics |= {f"longcalld_{name}": diploid[name] for name in ("snvs", "small_insertions", "small_deletions")}
    metrics["longcalld_autosomes_without_snvs"] = without_snvs(diploid, autosomes)
    metrics["mosaic_variants"] = sum(1 for _ in records("mosaic.vcf.gz", AUTOSOMES))
    metrics |= count_structural("sv.vcf.gz")
    metrics |= count_copy_numbers(json.loads(Path("cnvs.json").read_text()))
    metrics |= compare_chrx(diploid, shared, karyotype, needed)
    write("metrics.json", {"schema_version": 1, "metrics": [entry(name, value) for name, value in metrics.items()]})
    htslib = subprocess.run(["bgzip", "--version"], check=True, text=True, capture_output=True).stdout.splitlines()[0].split()[-1]
    write("versions.json", {"python": platform.python_version(), "htslib": htslib})


def entry(name, value):
    """A metric. A text is the reason why there is no value."""
    if isinstance(value, str):
        return {"metric": name, "value": None, "reason": value}
    return {"metric": name, "value": round(value, 4), "reason": None}


@contextmanager
def decompressed(path):
    """The lines of a compressed file, as bytes. A damaged file is an error, and never a smaller count."""
    with subprocess.Popen(["bgzip", "--decompress", "--stdout", path], stdout=subprocess.PIPE) as process:
        yield process.stdout
    if process.returncode:
        sys.exit(f"{path} cannot be read to its end")


def records(path, contigs):
    """The columns of each record on some contigs."""
    with decompressed(path) as lines:
        for line in lines:
            if line[:1] != b"#":
                columns = line.decode().rstrip("\n").split("\t")
                if columns[0] in contigs:
                    yield columns


def count_small(path, shared=None):
    """Count the small variants with the filter PASS on the autosomes by class, and the genotypes of SNVs, also on chrX outside `shared`.

    The SNVs of each autosome are counted by its name too.
    """
    counts = Counter()
    for contig, position, _, reference, alternatives, _, passed, _, _, values, *_ in records(path, AUTOSOMES | {"chrX"}):
        if passed != "PASS":
            continue
        alleles = [reference, *alternatives.split(",")]
        genotype = [None if code == "." else alleles[int(code)] for code in re.split("[/|]", values.split(":", 1)[0])]
        zygosity = snv_zygosity(reference, genotype)
        if contig == "chrX":
            if zygosity and shared is not None and not any(start < int(position) <= end for start, end in shared):
                counts[f"chrx_{zygosity}"] += 1
            continue
        if zygosity:
            counts[zygosity] += 1
        for allele in {*genotype} - {None, reference}:
            if fits_snv(reference, allele):
                changes = [(old, new) for old, new in zip(reference.upper(), allele.upper(), strict=True) if old != new]
                counts["snvs"] += len(changes)
                counts[contig] += len(changes)
                counts["transitions"] += sum(change in TRANSITIONS for change in changes)
            elif re.fullmatch("[A-Za-z]+", allele):  # Not the * of a deletion that has a record of its own
                counts["small_insertions" if len(allele) > len(reference) else "small_deletions"] += 1
    counts["transversions"] = counts["snvs"] - counts["transitions"]
    return counts


def snv_zygosity(reference, genotype):
    """het or hom if both alleles are known, neither is longer or shorter than the reference, and at least one differs from it. Otherwise None."""
    if len(genotype) != 2 or not all(allele and fits_snv(reference, allele) for allele in genotype) or set(genotype) == {reference}:
        return None
    return "hom" if genotype[0] == genotype[1] else "het"


def fits_snv(reference, allele):
    """Whether an allele has the length of the reference, as the reference itself does."""
    return len(allele) == len(reference) and allele != "*"


def without_snvs(counts, autosomes):
    """The number of autosomes without a single SNV. They come from the reference, because a callset does not name a chromosome that it lost."""
    if not autosomes:
        return "The reference has none of chr1 to chr22."
    return sum(counts[name] == 0 for name in autosomes)


def ratio(counts, above, below, needed, without):
    """One count divided by another, or the reason why this says nothing."""
    total = counts[above] + counts[below]
    if total < needed:
        return f"There are {total} SNVs {WHERE}, and a ratio needs {needed}."
    return counts[above] / counts[below] if counts[below] else without


def callable_fraction(path, min_quality):
    """The share of the bases of the autosomes with a genotype of enough quality. A base that two records cover counts for the first one."""
    autosomes = {name.encode() for name in AUTOSOMES}
    covered = confident = last = 0
    current = None
    with decompressed(path) as lines:
        for line in lines:
            contig, _, rest = line.partition(b"\t")
            if contig not in autosomes:
                continue
            position, _, reference, _, _, _, info, names, values = rest.split(b"\t")
            if contig != current:
                current, last = contig, 0
            position = int(position)
            end = int(info[4:]) if info[:4] == b"END=" else position + len(reference) - 1
            if end <= last:
                continue
            bases = end - max(position - 1, last)
            last = end
            covered += bases
            if names[:5] != b"GT:GQ":
                sys.exit(f"The records of {path} do not start with a genotype and its quality")
            genotype, quality = values.split(b":", 2)[:2]
            if b"." not in genotype and quality != b"." and int(quality) >= min_quality:
                confident += bases
    return confident / covered if covered else "The gVCF file of DeepVariant covers no base of chr1 to chr22."


def count_structural(path):
    counts = dict.fromkeys(SV_TYPES.values(), 0)
    for columns in records(path, AUTOSOMES):
        kind = re.search("(?:^|;)SVTYPE=([^;]+)", columns[7])[1]
        if kind not in SV_TYPES:
            sys.exit(f"{path} has a type of variant that nothing here counts: {kind}")
        counts[SV_TYPES[kind]] += 1
    return counts


def count_copy_numbers(callset):
    """The number of losses and gains, or the reasons why no caller judged the autosomes. A callset without calls must not look like a normal sample."""
    regions = [region for region in callset["regions"] if region["chromosome"] in AUTOSOMES]
    names = {"cnv_deletions": "DEL", "cnv_duplications": "DUP"}
    if all(region["reason"] for region in regions):
        reasons = dict.fromkeys(entry["reason"] for entry in [*callset["not_assessed"], *regions])
        return dict.fromkeys(names, " ".join(["No caller judged the read depth of chr1 to chr22.", *reasons]))
    kinds = Counter(cnv["type"] for cnv in callset["cnvs"] if cnv["chromosome"] in AUTOSOMES)
    return {name: kinds[kind] for name, kind in names.items()}


def compare_chrx(counts, shared, karyotype, needed):
    """How heterozygous chrX is beside the autosomes, and how far that is from what the karyotype lets expect: 0 for one copy, and 1 for more."""
    relative = relative_heterozygosity(counts, shared, needed)
    if isinstance(relative, str):
        difference = relative
    elif karyotype["sex_chromosomes"] == "not_confident":
        difference = f"The number of copies of chrX is not known: {karyotype['reason']}"
    else:
        expected = 0 if karyotype["sex_chromosomes"].count("X") == 1 else 1
        difference = abs(relative - expected)
    return {"chrx_relative_heterozygosity": relative, "chrx_difference_from_karyotype": difference}


def relative_heterozygosity(counts, shared, needed):
    if shared is None:
        return "There is no file with the pseudoautosomal regions of chrX."
    shares = []
    for where, het, hom in (("on chrX", "chrx_het", "chrx_hom"), (WHERE, "het", "hom")):
        total = counts[het] + counts[hom]
        if total < needed:
            return f"longcallD has {total} SNVs with a full genotype {where}, and a share needs {needed}."
        shares.append(counts[het] / total)
    chrx, autosomes = shares
    return chrx / autosomes if autosomes else f"longcallD has no heterozygous SNV {WHERE} to compare with."


def regions(path, contig):
    """The start and end of each region of a BED file on one contig."""
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    found = [(int(row[1]), int(row[2])) for row in rows if row[0] == contig]
    if not found:
        sys.exit(f"{path} has no region on {contig}")
    return found


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
