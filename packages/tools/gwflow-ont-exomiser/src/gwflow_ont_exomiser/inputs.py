from dataclasses import dataclass


@dataclass(frozen=True)
class Data:
    """The two archives with the data of Exomiser as published: RELEASE_hg38.zip and RELEASE_phenotype.zip."""

    genome: object
    phenotype: object

    def __post_init__(self):
        if not self.genome or not self.phenotype:
            raise ValueError("Data needs the archives genome and phenotype")
