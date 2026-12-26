import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from gwflow_ont_module_result import Locus


@dataclass(frozen=True)
class Reference:
    """The reference genome of the alignment, and its FASTA index. It must be GRCh38."""

    fasta: object
    fai: object


@dataclass(frozen=True)
class RepeatCatalogue:
    """The file `STRchive-loci.json` of a release of STRchive, and the name of that release. The file does not name it."""

    path: str | Path
    version: str

    def __post_init__(self):
        if not self.version:
            raise ValueError("Provide the version of the catalogue")


def repeat_loci(catalogue: RepeatCatalogue, names: Sequence[str]) -> list[Locus]:
    """The loci of this module: the chosen entries of the catalogue, which must exist when the workflow is defined."""
    if isinstance(names, str) or not names or len(set(names)) < len(names):
        raise ValueError("Choose at least one locus of the catalogue, and each one once")
    entries = {entry["id"]: entry for entry in json.loads(Path(catalogue.path).read_text())}
    if unknown := [name for name in names if name not in entries]:
        raise ValueError(f"{catalogue.version} has no locus {', '.join(unknown)}")
    return [Locus(name, f"Length of the repeat in {entry['gene']} ({name} in {catalogue.version})", [entry["gene"]],
                  [(entry["chrom"], entry["start_hg38"], entry["stop_hg38"])], decides=["small", "structural"]) for name in names for entry in [entries[name]]]
