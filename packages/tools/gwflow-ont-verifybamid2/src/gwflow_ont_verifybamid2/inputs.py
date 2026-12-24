from dataclasses import dataclass


@dataclass(frozen=True)
class ContaminationPanel:
    """The three files of a VerifyBamID2 reference panel, and the reference FASTA with its index.

    VerifyBamID2 calls the files of the panel the SVD files. Their names end in `.UD`, `.mu`, and `.bed`.
    """

    ud: object
    mu: object
    bed: object
    fasta: object
    fai: object

    def __post_init__(self):
        if not all((self.ud, self.mu, self.bed, self.fasta, self.fai)):
            raise ValueError("ContaminationPanel needs three panel files, a FASTA file, and its index")
