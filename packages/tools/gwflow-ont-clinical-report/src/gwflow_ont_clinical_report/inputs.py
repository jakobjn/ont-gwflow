import re
from collections.abc import Sequence
from dataclasses import dataclass

from gwflow_ont_samples import Run


@dataclass(frozen=True)
class SignedReview:
    """The file of a signed review record, and what the run manifest says of its sample.

    A Logical input carries all of it to the job, so no command line shows what people wrote. `sha256` is the checksum of the record that
    was checked. The job refuses another one.
    """

    path: object
    sha256: str
    sample_id: str
    runs: Sequence[Run]

    def __post_init__(self):
        if not self.path or not self.sample_id or not self.runs or not re.fullmatch("[0-9a-f]{64}", self.sha256):
            raise ValueError("SignedReview needs a path, a SHA-256 checksum, a sample ID, and runs")

    @property
    def identity(self):
        """The identity of the Logical input."""
        return {"record_sha256": self.sha256, "sample_id": self.sample_id, "runs": [
            {"key": run.key, "run_id": run.run_id, "sequencer_software": run.sequencer_software, "basecall_model": run.basecall_model,
             "modified_base_model": run.modified_base_model} for run in self.runs]}


@dataclass(frozen=True)
class ReviewedCallset:
    """One compressed VCF file, and what the report says it holds. The report explains the fields of the integrated callset."""

    vcf: object
    title: str

    def __post_init__(self):
        if not self.vcf or not self.title:
            raise ValueError("ReviewedCallset needs a file and a title")
