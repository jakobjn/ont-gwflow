import csv
import re
from dataclasses import dataclass
from pathlib import Path

from gwflow_ont_module_result import Locus

COLUMNS = {"Chromosome", "Start", "End", "Methylated_allele", "Name", "Reference"}


@dataclass(frozen=True)
class Reference:
    """The reference genome of the alignment, and its FASTA index. It must be GRCh38."""

    fasta: object
    fai: object


@dataclass(frozen=True)
class ImprintedRegions:
    """The file `Imprinted_DMR_List_V1.GRCh38.tsv` of PatMat, and the name of the release that has it."""

    path: str | Path
    version: str

    def __post_init__(self):
        if not self.version:
            raise ValueError("Provide the version of the imprinted regions")


def methylation_loci(regions: ImprintedRegions, min_studies: int) -> list[Locus]:
    """The loci of this module: each region that at least `min_studies` different studies found. The file must exist when the workflow is defined."""
    with Path(regions.path).open(newline="") as file:
        rows = csv.DictReader(file, delimiter="\t")
        if missing := COLUMNS - set(rows.fieldnames or ()):
            raise ValueError(f"The imprinted regions have no column {', '.join(sorted(missing))}")
        # A study can be named twice.
        chosen = [row for row in rows if len(set(row["Reference"].split(","))) >= min_studies]
    if not chosen:
        raise ValueError(f"The imprinted regions have none that {min_studies} studies found")
    return [_locus(row, regions.version) for row in chosen]


def _locus(row, version):
    chromosome, start, end = row["Chromosome"], int(row["Start"]), int(row["End"])
    names = list(dict.fromkeys(re.split("[,;/]", row["Name"])))
    # Some names are those of a region, such as KvDMR1 or GNAS_Ex1A.
    genes = [name for name in names if not re.search("_|DMR|Cluster", name)]
    parent = {"Maternal": "mother", "Paternal": "father"}[row["Methylated_allele"]]
    return Locus(
        re.sub("[^A-Za-z0-9.-]+", "_", f"{(genes or names)[0]}_{chromosome}_{start + 1}"),
        f"Methylation of {', '.join(names)} at {chromosome}:{start + 1:,}-{end:,}. According to {version}, usually only the copy from the {parent} is methylated.",
        genes, [(chromosome, start, end)], decides=())
