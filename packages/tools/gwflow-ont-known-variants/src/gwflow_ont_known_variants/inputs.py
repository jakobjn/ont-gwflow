from dataclasses import dataclass, fields


@dataclass(frozen=True)
class Collections:
    """Public collections of variants for GRCh38 as VCF files, each under its name in the reference bundle. Each can be missing."""

    colorsdb_small_vcf: object = None
    colorsdb_sv_vcf: object = None
    ont1000g_sv_vcf: object = None
    gnomad_small_vcf: object = None
    gnomad_sv_vcf: object = None
    clinvar_vcf: object = None

    def __post_init__(self):
        if not self.given:
            raise ValueError("Collections needs at least one file")

    @property
    def given(self):
        """The files that are there, by their name."""
        return {name: path for name, path in vars(self).items() if path}


DATABASES = tuple(field.name for field in fields(Collections))
