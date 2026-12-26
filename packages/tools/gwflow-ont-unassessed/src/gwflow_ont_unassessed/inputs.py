from collections.abc import Sequence
from dataclasses import dataclass

from gwflow_ont_module_result import Locus

# A module whose own gate failed has run, so it writes its document itself.
CAUSES = "switched_off", "always"


@dataclass(frozen=True)
class UnassessedModule:
    """A module that does not run: its loci, and the cause and the reason why nobody judged them, which are the same for all of them."""

    loci: Sequence[Locus]
    cause: str
    reason: str

    def __post_init__(self):
        if not self.loci or not all(isinstance(locus, Locus) for locus in self.loci):
            raise ValueError("Provide the loci of the module, because a reader has to know what was not assessed")
        if self.cause not in CAUSES or not self.reason:
            raise ValueError(f"Provide a reason, and one of the causes {', '.join(CAUSES)}, not {self.cause}")
