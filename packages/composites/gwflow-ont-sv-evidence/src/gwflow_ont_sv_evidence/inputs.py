from dataclasses import dataclass


@dataclass(frozen=True)
class SvReferences:
    """The reference files of the callers. Each is a path or a Retained output.

    `fasta` is the uncompressed file that the sample was aligned to, and `fai` its samtools index. `tandem_repeats` is a BED file, and `graph`
    an rGFA file of minigraph with the same reference. `par_regions` is a BED file, and is needed if the reference has chrX or chrY.
    """

    fasta: object
    fai: object
    tandem_repeats: object
    graph: object
    par_regions: object | None = None

    def __post_init__(self):
        if missing := [name for name in ("fasta", "fai", "tandem_repeats", "graph") if not getattr(self, name)]:
            raise ValueError(f"SvReferences needs {', '.join(missing)}")
