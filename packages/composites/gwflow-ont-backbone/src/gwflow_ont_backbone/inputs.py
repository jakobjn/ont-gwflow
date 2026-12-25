from dataclasses import dataclass

from gwflow_ont_aardvark import Callsets


@dataclass(frozen=True)
class BackboneCalls:
    """All calls of one sample. `callsets` has the small and the structural variants, and `cnvs` is the JSON document with the copy-number variants."""

    callsets: Callsets
    cnvs: object

    def __post_init__(self):
        if not isinstance(self.callsets, Callsets):
            raise TypeError("Expected Callsets")
        if not self.cnvs:
            raise ValueError("Provide the callset of copy-number variants")

    @property
    def files(self):
        callsets = self.callsets
        vcfs = [callsets.deepvariant, callsets.longcalld, callsets.longcalld_sv, callsets.longcalld_mosaic, callsets.consensus]
        return [*(path for callset in vcfs for path in (callset.vcf, callset.tbi)), callsets.raw_calls, self.cnvs]
