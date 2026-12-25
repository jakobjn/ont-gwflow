from dataclasses import dataclass

from gwflow_ont_samples import Callset


@dataclass(frozen=True)
class MergedCalls:
    """The outputs of the merge of one sample, and its callset of copy-number variants, which is a JSON document. Each file is a path or a Retained output."""

    merged: Callset
    mosaic: Callset
    cnvs: object

    def __post_init__(self):
        if not isinstance(self.merged, Callset) or not isinstance(self.mosaic, Callset):
            raise TypeError("Expected a Callset for merged and mosaic")
        if self.merged.key != self.mosaic.key:
            raise ValueError(f"The callsets are of different samples: {self.merged.key}, {self.mosaic.key}")
        if not self.cnvs:
            raise ValueError("Provide the callset of copy-number variants")

    @property
    def key(self):
        return self.merged.key
