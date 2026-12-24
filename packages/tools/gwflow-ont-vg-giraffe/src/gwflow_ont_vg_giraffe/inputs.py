from dataclasses import dataclass, fields


@dataclass(frozen=True)
class _Files:
    """Each file is a path or a Retained output."""

    def __post_init__(self):
        for field in fields(self):
            if getattr(self, field.name) in (None, ""):
                raise ValueError(f"{type(self).__name__} needs {field.name}")


@dataclass(frozen=True)
class GraphReference(_Files):
    """A graph in GBZ format with GRCh38 paths, and the FASTA index of the GRCh38 reference that every result refers to."""

    gbz: object
    fai: object


@dataclass(frozen=True)
class SamplingInputs(_Files):
    """A graph, the haplotype index that `vg_index` made of it, and the k-mer counts of a sample."""

    gbz: object
    haplotype_index: object
    kmers: object
