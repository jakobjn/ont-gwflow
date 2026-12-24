"""Prepare small test files with the real tools of an image."""

import subprocess


def in_image(image, directory, script, **options):
    """Run a Bash script in the runtime environment of an image, with a directory as its work directory. Return its output."""
    command = ["apptainer", "--quiet", "exec", "--containall", "--bind", directory, "--pwd", directory, image,
               "micromamba", "run", "-p", "/opt/conda/envs/runtime", "bash", "-euo", "pipefail", "-c", script]
    return subprocess.run(list(map(str, command)), check=True, text=True, stdout=subprocess.PIPE, **options).stdout


def sam(records, references, read_groups=("@RG\tID:R1\tSM:S1",)):
    """The text of a sorted SAM file. A record is the first 11 fields of a line, and gets the ID of the first read group."""
    order = [name for name, _ in references] + ["*"]
    records = sorted(records, key=lambda record: (order.index(record[2]), record[3]))
    group = read_groups[0].split("\tID:")[1].split("\t")[0]
    header = ["@HD\tVN:1.6\tSO:coordinate", *(f"@SQ\tSN:{name}\tLN:{length}" for name, length in references), *read_groups]
    return "\n".join([*header, *("\t".join([*map(str, record), f"RG:Z:{group}"]) for record in records), ""])


def alignment(image, directory, records, references, **options):
    """Write a sorted and indexed BAM file with the samtools of an image, and return the paths of both files."""
    text = sam(records, references, **options)
    in_image(image, directory, "samtools view --bam --no-PG --write-index -o a.bam##idx##a.bam.bai -", input=text)
    return directory / "a.bam", directory / "a.bam.bai"
