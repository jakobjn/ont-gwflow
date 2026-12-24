from dataclasses import dataclass

PANEL = "contamination_ud", "contamination_mu", "contamination_bed"


@dataclass(frozen=True)
class GateReferences:
    """The reference files of the checks. The field names are those of the files in a reference bundle.

    A check whose files are missing is not assessed, and the verdict says so.
    """

    fasta: object
    fai: object
    identity_sites: object = None
    contamination_ud: object = None
    contamination_mu: object = None
    contamination_bed: object = None
    depth_regions: object = None

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("GateReferences needs a FASTA file and its index")
        if self.panel and not all(self.panel):
            raise ValueError(f"GateReferences needs all of {', '.join(PANEL)}, or none")

    @property
    def panel(self):
        """The three files of the contamination panel, or nothing."""
        files = [getattr(self, name) for name in PANEL]
        return files if any(files) else []
