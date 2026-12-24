from dataclasses import dataclass, fields


@dataclass(frozen=True)
class IndexedGraph:
    """The files of a reference bundle that this arm needs. Each is a path or a Retained output.

    `haplotype_index` comes from `vg_index`, and `fai` is the FASTA index of the GRCh38 reference that every result refers to.
    """

    gbz: object
    haplotype_index: object
    fai: object

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"IndexedGraph needs {field.name}")
