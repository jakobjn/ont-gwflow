from dataclasses import dataclass, fields

from gwflow_ont_cnv_evidence import CnvReferences
from gwflow_ont_deepvariant import CallingReference
from gwflow_ont_longcalld import Reference as LongcalldReference
from gwflow_ont_sv_evidence import SvReferences


@dataclass(frozen=True)
class CallReferences:
    """The reference files of each caller, by its alias in the composite. All must name the genome that the sample was aligned to."""

    deepvariant: CallingReference
    longcalld: LongcalldReference
    sv: SvReferences
    cnv: CnvReferences

    def __post_init__(self):
        if other := [name for name in ("longcalld", "sv", "cnv") if getattr(self, name).fasta != self.deepvariant.fasta]:
            raise ValueError(f"{', '.join(other)} and deepvariant have different FASTA files")

    @property
    def files(self):
        """Every reference file once, although the callers share most of them."""
        records = [getattr(self, field.name) for field in fields(self)]
        found = [getattr(record, field.name) for record in records for field in fields(record) if field.name != "contigs"]
        return [*dict.fromkeys(file for file in found if file)]
