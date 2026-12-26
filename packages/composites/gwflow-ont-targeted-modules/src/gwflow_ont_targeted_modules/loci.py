from gwflow_ont_locityper import panel_loci
from gwflow_ont_modkit import methylation_loci
from gwflow_ont_module_result import Locus
from gwflow_ont_repeats import repeat_loci

NEVER_ASSESSED = (
    "This region of the genome is there more than once, and the copies are nearly the same. No way to tell them apart is validated in this pipeline. So neither a variant that a "
    "caller reports here nor its absence can be trusted. Only a test that is made for these genes can answer this."
)


# Until the laboratory has chosen its loci. They have no place, so they decide nothing.
NO_PANEL = Locus("panel", "Genes with very different haplotypes, such as those of HLA, KIR, MUC, and FCGR", decides=())
NO_REPEATS = Locus("repeats", "Repeats that cause a disease if they are too long", decides=())
# If the bundle has no list of them
NO_REGIONS = Locus("imprinted_regions", "Methylation of the regions where usually only the copy from one parent is methylated", decides=())


def never_assessed_loci() -> list[Locus]:
    """The genes that no module judges in any sample. The regions hold everything that has a copy, and `genes` names all genes there that make a protein."""
    everything = "small", "structural", "copy_number"
    # Places of GRCh38 from Ensembl 116, and of the segmental duplications from the UCSC Genome Browser, read in December 2026
    return [
        Locus("SMN1_SMN2", "SMN1 and SMN2 (spinal muscular atrophy)", ["SMN1", "SMN2", "SERF1A", "SERF1B", "NAIP", "GTF2H2"], [("chr5", 70025240, 71067723)],
              decides=everything),
        Locus("PMS2", "PMS2 (Lynch syndrome)", ["PMS2", "RSPH10B", "RSPH10B2", "CCZ1", "CCZ1B"], [("chr7", 5893637, 6009130), ("chr7", 6735304, 6832887)],
              decides=everything),
        Locus("GBA1", "GBA1 (Gaucher disease)", ["GBA1", "MTX1"], [("chr1", 155208694, 155220964), ("chr1", 155230975, 155245178)], decides=everything),
    ]


def locityper_loci(bed) -> list[Locus]:
    """The loci in the BED file of the panel. Without this file, one locus stands for all of them."""
    if not bed:
        return [NO_PANEL]
    loci = panel_loci(bed)
    for locus in loci:
        for never in never_assessed_loci():
            if any(overlap(own, other) for own in locus.regions for other in never.regions):
                raise ValueError(f"The panel of Locityper has the locus {locus.name}, but {never.title} is never assessed. Remove the locus from the panel")
    return loci


def chosen_repeats(references, names) -> list[Locus]:
    """The repeats that the laboratory chose. Without a choice or a catalogue, one locus stands for all of them."""
    return repeat_loci(references.repeat_catalogue, names) if references.strchive_loci and names else [NO_REPEATS]


def imprinted_loci(references, min_studies) -> list[Locus]:
    return methylation_loci(references.imprinted, min_studies) if references.imprinted_regions else [NO_REGIONS]


def overlap(first, second):
    return first[0] == second[0] and first[1] < second[2] and second[1] < first[2]
