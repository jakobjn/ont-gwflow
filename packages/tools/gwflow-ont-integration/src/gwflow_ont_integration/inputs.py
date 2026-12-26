from collections.abc import Mapping
from dataclasses import dataclass, fields

from gwflow_ont_samples import Callset


@dataclass(frozen=True)
class Evidence:
    """Everything that was found in one sample. Each file is a path or a Retained output.

    `phased` and `mosaic` are the callsets with their tiers, and `gvcf` is that of DeepVariant. `cnvs` and `karyotype` are the documents of the sample, `phase_blocks` and
    `phase_genes` the tables of the phase, and `modules` holds the result of every module by its name, also of those that did not run.
    """

    phased: Callset
    mosaic: Callset
    gvcf: object
    cnvs: object
    karyotype: object
    phase_blocks: object
    phase_genes: object
    modules: Mapping[str, object]

    def __post_init__(self):
        if not isinstance(self.phased, Callset) or not isinstance(self.mosaic, Callset):
            raise TypeError("Expected a Callset for phased and mosaic")
        if self.phased.key != self.mosaic.key:
            raise ValueError(f"The callsets are of different samples: {self.phased.key}, {self.mosaic.key}")
        if missing := [field.name for field in fields(self) if not getattr(self, field.name)]:
            raise ValueError(f"Evidence needs {', '.join(missing)}")
        if missing := [name for name, result in self.modules.items() if not result]:
            raise ValueError(f"Evidence needs the result of {', '.join(missing)}")

    @property
    def key(self):
        return self.phased.key


@dataclass(frozen=True)
class Reference:
    """The files of the reference bundle: the genes with their exons, and the pseudoautosomal regions. A reference without chrX and chrY needs no such regions."""

    genes_gff3: object
    par_regions: object | None = None

    def __post_init__(self):
        if not self.genes_gff3:
            raise ValueError("Reference needs genes_gff3")
