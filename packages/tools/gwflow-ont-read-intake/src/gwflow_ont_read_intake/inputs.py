"""The input is a `Run` of `gwflow_ont_samples`, which `validate` gave the identity of its reads, or a `PreparedRun`."""

from dataclasses import dataclass

from gwflow_ont_samples import Run


@dataclass(frozen=True)
class PreparedRun:
    """A run whose reads another Task of the same workflow made. gwflow follows that file, so no identity is compared."""

    run_id: str
    basecall_model: str
    modified_base_model: str
    reads: object

    @property
    def identity(self):
        return {"run_id": self.run_id, "basecall_model": self.basecall_model, "modified_base_model": self.modified_base_model}


__all__ = ["PreparedRun", "Run"]
