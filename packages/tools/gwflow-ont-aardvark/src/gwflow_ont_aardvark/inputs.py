from dataclasses import dataclass

from gwflow_ont_samples import Callset

VCFS = "deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus"


@dataclass(frozen=True)
class Callsets:
    """The callsets of one sample. A callset can have no records.

    `deepvariant` has all records of DeepVariant, also those that it did not call. `longcalld`, `longcalld_sv`, and `longcalld_mosaic` are longcallD's small,
    structural, and mosaic variants. `consensus` has the structural variants of all callers, and `raw_calls` is the table of the consensus with every call.
    """

    deepvariant: Callset
    longcalld: Callset
    longcalld_sv: Callset
    longcalld_mosaic: Callset
    consensus: Callset
    raw_calls: object

    def __post_init__(self):
        callsets = [getattr(self, name) for name in VCFS]
        if not all(isinstance(callset, Callset) for callset in callsets):
            raise TypeError("Expected a Callset for each callset except raw_calls")
        if len({callset.key for callset in callsets}) > 1:
            raise ValueError(f"The callsets are of different samples: {', '.join(callset.key for callset in callsets)}")
        if not self.raw_calls:
            raise ValueError("Provide the table with the calls behind the consensus")

    @property
    def key(self):
        return self.deepvariant.key


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, its samtools index, and two BED files. Each is a path or a Retained output.

    `tandem_repeats` divides the genome in two strata. `par_regions` has the pseudoautosomal regions, and is needed if the reference has chrX or chrY.
    """

    fasta: object
    fai: object
    tandem_repeats: object
    par_regions: object | None = None

    def __post_init__(self):
        if not self.fasta or not self.fai or not self.tandem_repeats:
            raise ValueError("Reference needs a FASTA file, its index, and the tandem repeats")
