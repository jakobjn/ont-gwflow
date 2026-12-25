from dataclasses import dataclass, fields


@dataclass(frozen=True)
class SampleCalls:
    """The callsets of one sample. Each is a path or a Retained output, and all but `cnvs` are compressed VCF files.

    `cnvs` is a CNV callset document. The callsets of longcallD must be diploid on chrX, as that caller writes them.
    """

    deepvariant_vcf: object
    deepvariant_gvcf: object
    longcalld_small_vcf: object
    longcalld_mosaic_vcf: object
    sv_vcf: object
    cnvs: object

    def __post_init__(self):
        if missing := [field.name for field in fields(self) if not getattr(self, field.name)]:
            raise ValueError(f"SampleCalls needs {', '.join(missing)}")
