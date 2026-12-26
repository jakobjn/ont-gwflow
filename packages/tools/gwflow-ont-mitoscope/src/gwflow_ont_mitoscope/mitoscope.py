"""Call variants of the mitochondrial genome with the steps of MitoScope. The job carries this text behind that of `ModuleResult`.

Usage: mitoscope.py REQUEST, where REQUEST is a JSON object. It reads the staged files, and writes result.json, calls.vcf.gz with its index, and versions.json.
"""

import gzip
import os
import re
import statistics
import subprocess
import sys

CONTIG = "chrM"
# Baldur writes no allele that fewer reads have, or that only one strand has.
MIN_ALLELE_READS = 3
LIMITATIONS = [
    "No other part of this pipeline calls variants of the mitochondrial genome. So the callsets and the report of the nuclear genome say nothing about it.",
    "The share of changed molecules is that of the sequenced tissue. It can be higher or lower in another tissue, and in blood it can be too low to see.",
    "Copies of mitochondrial sequence in the nucleus can look like a variant with a low share. Reads that extend into other sequence, and reads with methylation, are left out. "
    "Without methylation in the reads, only the first of these two signs is there.",
    "A duplication, an inversion, and a deletion in a smaller share than the deletion caller needs are not seen, and neither is a loss of mitochondrial genomes.",
    "An insertion or a deletion next to a run of equal bases is only in the callset, with the filter homopolymer. Its share is not reliable.",
]


def main():
    request = json.loads(sys.argv[1])
    small, large, origin = (locus["name"] for locus in request["loci"])
    result = ModuleResult("mitoscope", request["sample"], request["loci"], LIMITATIONS)
    result.not_assessed(origin, "always", "Baldur does not join the parts of a read that lie on both sides of position 1, and the aligner cuts off a change right next to it.")
    check_reference()
    counts = select_reads(request)
    call(request)
    write_callset(request["sample"])
    depth = read_depth(request["loci"][0]["regions"][0])
    if reason := why_not(counts, depth, request["min_depth"]):
        result.not_assessed(small, "gate_failed", reason)
        result.not_assessed(large, "gate_failed", reason)
        below = None
    else:
        variants, deletions, below = read_callset(request)
        result.assessed(small, variants)
        result.assessed(large, deletions)
    for name, count in counts.items():
        result.measure(name, count)
    used = counts["reads_used"]
    no_reads = None if used else "No read was used."
    result.measure("median_depth", statistics.median_low(depth) if used else None, no_reads)
    result.measure("lowest_depth", min(depth) if used else None, no_reads)
    visible = min(1, round(MIN_ALLELE_READS / min(depth), 3)) if min(depth) else None
    result.measure("lowest_visible_share", visible, None if visible else "A position has no read.")
    result.measure("variants_below_the_reported_share", below, "The callset was not judged." if below is None else None)
    result.write("result.json")
    write_versions()


def run(*command, **options):
    return subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True, **options).stdout


def shell(command):
    subprocess.run(["bash", "-euo", "pipefail", "-c", command], check=True)


def check_reference():
    """Positions mean the same only if the genome has the sequence that the resources are made for."""
    wanted, found = ("".join(run("samtools", "faidx", path, name).splitlines()[1:]).upper() for path, name in (("MT.fasta", "MT"), ("genome.fa", CONTIG)))
    if wanted != found:
        Path("wrong_reference").touch()
        raise SystemExit("chrM of the genome is another sequence")


def count_reads(path):
    with open(path) as lines:
        return sum(1 for _ in lines) // 4


def select_reads(request):
    """Write the mitochondrial reads to selected.mt.bam, and return how many reads each step kept or left out."""
    # KMC keeps no read at all if there is a tab in the name line, and minimap2 needs tabs between the tags. MitoScope replaces them too.
    shell(f"samtools view -u sample.bam {CONTIG} | samtools fastq -T MM,ML - | tr '\\t' ' ' > all.fastq")
    everything = count_reads("all.fastq")
    if everything:
        run("kmc_tools", "-t2", "filter", "MT", "-ci1", "all.fastq", "-fq", f"-ci{request['min_kmers']}", "kept.fastq")
    else:
        # KMC fails if there is no read.
        Path("kept.fastq").touch()
    kept = count_reads("kept.fastq")
    shell("tr ' ' '\\t' < kept.fastq | minimap2 -ax map-ont -Y -y -t 2 MT.fasta - | samtools sort -o selected.bam -")
    run("samtools", "index", "selected.bam")
    os.mkdir("matplotlib")
    output = run("python", "/opt/mitoscope/filter_bam.py", "--input", "selected.bam", "--max_sc_threshold", str(request["max_unaligned"]),
                 "--max_meth_threshold", str(request["max_methylated"]), env=os.environ | {"MPLCONFIGDIR": "matplotlib"})
    printed = {words: int(number) for words, number in re.findall(r"^Number of (.+): +(\d+)$", output, flags=re.MULTILINE)}
    if sum(printed.values()) != kept:
        raise ValueError("The numbers of reads do not add up")
    return {
        "reads_aligned_to_chrm": everything,
        "reads_without_enough_mitochondrial_sequence": everything - kept,
        "reads_like_nuclear_copies": printed["reads discarded as NUMTs"],
        "reads_on_both_strands": printed["reads discarded as foldback"],
        "reads_used": printed["mitochondrial reads"],
    }


def call(request):
    length = str(request["min_deletion_length"])
    run("baldur", "--output-deletions", "--small-deletion-limit", length, "--large-deletion-limit", length,
        "--indel-thresholds", str(request["min_indel_share"]), str(request["min_indel_share"]), "--snv-thresholds", str(request["min_snv_share"]), str(request["sure_snv_share"]),
        "--homopolymer-limit", str(request["homopolymer_length"]), "-q", str(request["min_mapping_quality"]), "-Q", str(request["min_base_quality"]),
        "-I", str(request["max_indel_quality"]), "-T", "MT.fasta", "-n", request["sample"], "-o", "baldur", "selected.mt.bam")


def write_callset(sample):
    """Give the contig the name that it has in the genome, and each allele a record of its own."""
    Path("contig.txt").write_text(f"MT {CONTIG}\n")
    shell("bcftools norm --no-version --multiallelics -both baldur.vcf.gz | bcftools norm --no-version --atomize --atom-overlaps . | "
          "bcftools annotate --no-version --rename-chrs contig.txt --output calls.vcf.gz --output-type z --write-index=tbi")
    if run("bcftools", "query", "--list-samples", "calls.vcf.gz").split() != [sample]:
        raise ValueError("Baldur's callset is not of this sample")


def read_depth(region):
    """The number of reads at each judged position whose base is good enough, or that have a deletion there."""
    depth = []
    with open("baldur_depth.txt") as lines:
        for line in lines:
            _, position, _, reads, not_deleted, good, _ = line.split("\t")
            if region["start"] < int(position) <= region["end"]:
                depth.append(int(reads) - int(not_deleted) + int(good))
    if len(depth) != region["end"] - region["start"]:
        raise ValueError("Baldur has not looked at every position")
    return depth


def why_not(counts, depth, min_depth):
    if not counts["reads_aligned_to_chrm"]:
        return f"No read of the sample is aligned to {CONTIG}."
    if not counts["reads_used"]:
        return f"None of the {counts['reads_aligned_to_chrm']} reads on {CONTIG} is clearly from the mitochondrial genome."
    if missing := sum(1 for reads in depth if reads < min_depth):
        return f"{missing} positions of the mitochondrial genome have fewer than {min_depth} reads."
    return None


def read_callset(request):
    """The findings about small variants and about deletions, and the number of variants that are in too few molecules to report."""
    variants, deletions, below = [], [], 0
    judged, = request["loci"][0]["regions"]
    with gzip.open("calls.vcf.gz", "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            _, position, _, ref, alt, _, tier, info, names, values = line.rstrip("\n").split("\t")
            position, values = int(position), dict(zip(names.split(":"), values.split(":")))
            large = alt == "<DEL>"
            # The filter of a record is that of its best allele, so a small variant has another one for each allele.
            if (tier if large else values["AFLT"].split(",")[1]) != "PASS" or not judged["start"] < position <= judged["end"]:
                continue
            share = float(values["HPL"])
            reads = sum(int(values[strand].split(",")[1]) for strand in ("ADF", "ADR"))
            if share < request["min_reported_share"]:
                below += 1
            elif large:
                # Baldur gives the first deleted base as the position. A callset normally has the base before it.
                deletions.append(describe_deletion(position - 1, int(re.search(r"(?:^|;)END=(\d+)", info)[1]), share, reads))
            else:
                variants.append(describe_variant(position, ref, alt, share, reads))
    return variants, deletions, below


def describe_variant(position, ref, alt, share, reads):
    name = f"m.{position}{ref}>{alt}" if len(ref) == len(alt) == 1 else f"{ref} to {alt} at position {position}"
    text = f"{name} is in about {share:.0%} of the mitochondrial molecules ({reads} reads)."
    return ModuleResult.finding("mitochondrial_variant", text, [(CONTIG, position - 1, position - 1 + len(ref))],
                                [ModuleResult.variant(CONTIG, position, ref, alt, share=round(share, 3))], position=position, ref=ref, alt=alt, share=round(share, 3), reads=reads)


def describe_deletion(start, end, share, reads):
    text = f"The bases {start + 1} to {end} ({end - start} bases) are missing in about {share:.0%} of the mitochondrial molecules ({reads} reads)."
    # The position of a symbolic allele is the base before it.
    variant = ModuleResult.variant(CONTIG, start, "N", "<DEL>", type="DEL", end=end, share=round(share, 3))
    return ModuleResult.finding("mitochondrial_deletion", text, [(CONTIG, start, end)], [variant], length=end - start, share=round(share, 3), reads=reads)


def write_versions():
    # The script of MitoScope does not know its own version.
    versions = {"mitoscope": "0.6.3", "baldur": run("baldur", "--version").split()[1], "minimap2": run("minimap2", "--version").strip()}
    versions["kmc"] = re.search(r"ver\. (\S+)", subprocess.run(["kmc_tools"], capture_output=True, text=True).stdout)[1]
    versions |= {tool: run(tool, "--version").split()[1] for tool in ("samtools", "bcftools")}
    Path("versions.json").write_text(json.dumps(versions) + "\n")


main()
