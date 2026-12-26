from gwflow_ont_module_result import Locus

NEVER_ASSESSED = (
    "This region of the genome is there more than once, and the copies are nearly the same. No way to tell them apart is validated in this pipeline. So neither a variant that a "
    "caller reports here nor its absence can be trusted. Only a test that is made for these genes can answer this."
)


def never_assessed_loci() -> list[Locus]:
    """The genes that no module judges in any sample. The regions hold everything that has a copy, and `genes` names all genes there that make a protein."""
    # Places of GRCh38 from Ensembl 116, and of the segmental duplications from the UCSC Genome Browser, read in December 2026
    return [
        Locus("SMN1_SMN2", "SMN1 and SMN2 (spinal muscular atrophy)", ["SMN1", "SMN2", "SERF1A", "SERF1B", "NAIP", "GTF2H2"], [("chr5", 70025240, 71067723)]),
        Locus("PMS2", "PMS2 (Lynch syndrome)", ["PMS2", "RSPH10B", "RSPH10B2", "CCZ1", "CCZ1B"], [("chr7", 5893637, 6009130), ("chr7", 6735304, 6832887)]),
        Locus("GBA1", "GBA1 (Gaucher disease)", ["GBA1", "MTX1"], [("chr1", 155208694, 155220964), ("chr1", 155230975, 155245178)]),
    ]
