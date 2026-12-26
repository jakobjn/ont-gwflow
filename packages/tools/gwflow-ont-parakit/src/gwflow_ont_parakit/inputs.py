from dataclasses import dataclass, fields

from gwflow_ont_module_result import Locus

# Places of GRCh38 from GENCODE 43, which is also the source of Parakit's own annotation
CYP21A2 = "chr6", 32038326, 32041644
# Both modules, as in the file of `config`. Each has one of the two genes. They are nearly the same from end to end, so a deletion or a fusion can have its ends anywhere in them.
MODULES = "chr6", 31980531, 32046127


@dataclass(frozen=True)
class ParakitReference:
    """The files of Parakit in the reference bundle. Each is a path or a Retained output.

    `graph` holds the sequence of both modules in public genomes, and `nodes` says which piece belongs to which module. `config` has the places of the
    modules in the genome, and `clinvar` the known variants of CYP21A2.
    """

    graph: object
    nodes: object
    config: object
    clinvar: object

    def __post_init__(self):
        for field in fields(self):
            if not getattr(self, field.name):
                raise ValueError(f"ParakitReference needs {field.name}")


def parakit_loci() -> list[Locus]:
    """The loci of this module."""
    return [
        Locus("known_variants", "Some known variants of CYP21A2, mostly those that also occur in its pseudogene (congenital adrenal hyperplasia)", ["CYP21A2"], [CYP21A2],
              decides=["small"]),
        Locus("fusions", "Fusions of CYP21A2 with its pseudogene CYP21A1P, but not every deletion of the whole gene (congenital adrenal hyperplasia)", ["CYP21A2"], [MODULES],
              decides=["structural", "copy_number"]),
    ]
