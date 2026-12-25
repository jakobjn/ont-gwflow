"""Run SVPG 1.5.0 with the options of the command line, and repair three things that a pipeline cannot use. It runs in the image."""

import os
import random
import subprocess

from svpg import SVCluster

# SVPG takes 100 random reads of a place with more. With a new seed each time, every run takes the same ones, whichever process does it.
SVCluster.sample = lambda reads, number: random.Random(0).sample(reads, number)
# SVPG starts minigraph with this function, and ignores a failure.
os.system = lambda command: subprocess.run(command, shell=True, check=True)

from svpg import main as svpg  # noqa: E402  It reads the command line, and imports the function above.

try:
    svpg.main()
except ValueError as error:
    # SVPG takes a sample without variants for one whose chromosomes have other names. The job has compared the names before.
    if not str(error).startswith("No overlapping contig names"):
        raise
    svpg.write_final_vcf([], [], [], [], svpg.ref_genome.references, svpg.ref_genome.lengths, svpg.options)
