"""Which release of phenotype.hpoa a file belongs to."""

import gzip
import re


def release_of_table(path):
    """SvAnna writes this into the head of its table of pairs."""
    with gzip.open(path, "rt") as lines:
        head = [next(lines, "") for _ in range(2)]
    found = re.search("HPOA=([^;]+);", "".join(head))
    return found and found[1]


def release_of_diseases(path):
    with open(path, encoding="utf-8") as lines:
        for line in lines:
            if line.startswith("#version:"):
                return line.partition(":")[2].strip()
            if not line.startswith("#"):
                return None
