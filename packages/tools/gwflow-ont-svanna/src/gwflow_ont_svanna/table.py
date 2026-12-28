"""Check the table of pairs that SvAnna made."""

import sys

TABLE, DISEASES = "data/phenotype/term-pair-similarity.csv.gz", "data/phenotype/phenotype.hpoa"

with gzip.open(TABLE, "rt") as lines:
    pairs = sum(line.startswith("HP:") for line in lines)
if not pairs:
    sys.exit("SvAnna made a table without any pair of terms")
release = release_of_diseases(DISEASES)
if release is None or release_of_table(TABLE) != release:
    sys.exit("The table and phenotype.hpoa do not name the same release")
print(f"The table has {pairs:,} pairs of terms", file=sys.stderr)
record_version()
