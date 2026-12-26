from dataclasses import dataclass, fields

from gwflow_ont_module_result import Locus

LENGTH = 16569  # Of the revised Cambridge Reference Sequence (rCRS), NC_012920.1, which is chrM of GRCh38
# minimap2 cuts off a change in the last bases of the reference, so the first and the last END bases are not judged.
END = 9
GENES = [f"MT-{name}" for name in (
    "ATP6", "ATP8", "CO1", "CO2", "CO3", "CYB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "RNR1", "RNR2", "TA", "TC", "TD", "TE", "TF", "TG", "TH",
    "TI", "TK", "TL1", "TL2", "TM", "TN", "TP", "TQ", "TR", "TS1", "TS2", "TT", "TV", "TW", "TY")]


@dataclass(frozen=True)
class MitoscopeReference:
    """The files of the reference bundle. Each is a path or a Retained output.

    `fasta` and `fai` are the genome that the sample was aligned to. The others are resources of MitoScope: the sequence of the mitochondrial genome,
    and its k-mers as the two files of a KMC database.
    """

    fasta: object
    fai: object
    mitochondrial_fasta: object
    kmers_pre: object
    kmers_suf: object

    def __post_init__(self):
        for field in fields(self):
            if not getattr(self, field.name):
                raise ValueError(f"MitoscopeReference needs {field.name}")


def mitoscope_loci() -> list[Locus]:
    """The loci of this module."""
    judged = [("chrM", END, LENGTH - END)]
    return [
        Locus("small_variants", "Small variants of the mitochondrial genome", GENES, judged, decides=["small"]),
        Locus("large_deletions", "Large deletions of the mitochondrial genome", GENES, judged, decides=["structural"]),
        Locus("origin", "Position 1 of the circular mitochondrial genome: the bases next to it, and deletions that go over it",
              regions=[("chrM", 0, END), ("chrM", LENGTH - END, LENGTH)], decides=["small", "structural"]),
    ]
