"""Downsample the unaligned reads of all runs of a genome together to one depth.

A Task runs the text of this file with the Python of its image, so it uses only the standard library.
"""

import json
import subprocess
import sys

# This line stays in the header of every file that is made from the reads, and production refuses such a file.
MARK = "@PG\tID:gwflow-ont-giab-reset\tPN:gwflow-ont-giab-reset\tDS:Downsampled for the benchmark. Never for a patient."
# The depth is the number of read bases for each known base of these chromosomes, which are one copy of a human genome.
CHROMOSOMES = {f"chr{name}" for name in (*range(1, 23), "X")}


def genome_bases(path):
    """Count the bases of the chromosomes that are not N."""
    count, counted = 0, False
    with open(path, "rb") as lines:
        for line in lines:
            if line.startswith(b">"):
                counted = line[1:].split()[0].decode() in CHROMOSOMES
            elif counted:
                bases = line.rstrip().upper()
                count += len(bases) - bases.count(b"N")
    return count


def usable(path, min_read_quality, threads):
    """Count the reads that reach the quality cut-off of the intake, and their bases."""
    chosen = subprocess.Popen(["samtools", "view", "--threads", threads, "--uncompressed", "--expr", f"[qs] >= {min_read_quality}", path],
                              stdout=subprocess.PIPE)
    report = subprocess.run(["samtools", "stats", "-"], stdin=chosen.stdout, stdout=subprocess.PIPE, text=True, check=True).stdout
    if chosen.wait():
        sys.exit(f"samtools could not read {path}")
    summary = dict(line.split("\t")[1:3] for line in report.splitlines() if line.startswith("SN\t"))
    return {"reads": int(summary["sequences:"]), "bases": int(summary["total length:"])}


def downsample(run, fraction, seed, threads):
    """samtools chooses by a hash of the read name and the seed, so every record of a read shares its fate."""
    source = f"{run}.unaligned.bam"
    header = subprocess.run(["samtools", "view", "--header-only", "--no-PG", source], stdout=subprocess.PIPE, text=True, check=True).stdout
    with open(f"{run}.header.sam", "w") as stream:
        stream.write(f"{header}{MARK}\n")
    chosen = subprocess.Popen(["samtools", "view", "--threads", threads, "--bam", "--subsample", repr(fraction), "--subsample-seed", str(seed), source],
                              stdout=subprocess.PIPE)
    with open(f"{run}.bam", "wb") as stream:
        subprocess.run(["samtools", "reheader", "--no-PG", f"{run}.header.sam", "-"], stdin=chosen.stdout, stdout=stream, check=True)
    if chosen.wait():
        sys.exit(f"samtools could not read {source}")


def main(target, seed, min_read_quality, threads, runs):
    size = genome_bases("genome.fa")
    if not size:
        sys.exit("The reference has none of the chromosomes chr1 to chr22 and chrX, so there is no depth to measure.")
    before = {run: usable(f"{run}.unaligned.bam", min_read_quality, threads) for run in runs}
    present = sum(count["bases"] for count in before.values()) / size
    if target > present:
        sys.exit(f"The reads with a mean Q-score of at least {min_read_quality} have a depth of {present:.2f}, "
                 f"so they cannot be downsampled to {target}.")
    fraction = target / present
    after = {}
    for run in runs:
        downsample(run, fraction, seed, threads)
        after[run] = usable(f"{run}.bam", min_read_quality, threads)
    with open("depth.json", "w") as stream:
        json.dump({
            "schema_version": 1, "target_depth": target, "seed": seed, "min_read_quality": min_read_quality, "genome_bases": size,
            "present_depth": round(present, 3), "fraction": fraction,
            "downsampled_depth": round(sum(count["bases"] for count in after.values()) / size, 3),
            "runs": [{"run": run, "present": before[run], "downsampled": after[run]} for run in runs],
        }, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5:])
