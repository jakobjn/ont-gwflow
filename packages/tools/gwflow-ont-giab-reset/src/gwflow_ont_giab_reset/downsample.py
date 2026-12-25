"""Downsample the unaligned reads of all runs of a genome together to one depth.

A Task runs the text of this file with the Python of its image, so it uses only the standard library.
"""

import json
import subprocess
import sys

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
        # samtools chooses by a hash of the read name and the seed, so every record of a read shares its fate.
        subprocess.run(["samtools", "view", "--threads", threads, "--bam", "--subsample", repr(fraction), "--subsample-seed", str(seed),
                        "--output", f"{run}.bam", f"{run}.unaligned.bam"], check=True)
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
