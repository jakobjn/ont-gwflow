from collections.abc import Mapping
from dataclasses import dataclass

from gwflow import CompositeTask, task_template
from gwflow_ont_homozygosity import homozygosity, homozygosity_loci
from gwflow_ont_locityper import Panel, locus_genotypes
from gwflow_ont_mitoscope import MitoscopeReference, mitoscope, mitoscope_loci
from gwflow_ont_modkit import Reference as MethylationReference
from gwflow_ont_modkit import modkit
from gwflow_ont_parakit import ParakitReference, parakit, parakit_loci
from gwflow_ont_repeats import Reference as RepeatReference
from gwflow_ont_repeats import repeats
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_severus import rearrangement_loci, severus
from gwflow_ont_unassessed import UnassessedModule, unassessed_modules

from .inputs import ModuleReferences
from .loci import NEVER_ASSESSED, chosen_repeats, imprinted_loci, locityper_loci, never_assessed_loci
from .parameters import ModuleParameters
from .resources import check_children, child_resources


@dataclass(frozen=True)
class Module:
    """What a module looks for, the reference files that it needs besides the genome, and why a science profile can have it switched off."""

    title: str
    files: tuple[str, ...] = ()
    why_off: str = ""


# The modules that can run
MODULES = {
    "locityper": Module("Genes with very different haplotypes, such as those of HLA", ("locityper_loci", "locityper_kmers", "locityper_db")),
    "parakit": Module("Some known variants of CYP21A2, and its fusions with the pseudogene (congenital adrenal hyperplasia)",
                      ("parakit_graph", "parakit_nodes", "parakit_config", "parakit_clinvar")),
    "mitoscope": Module("Small variants and large deletions of the mitochondrial genome", ("mitoscope_fasta", "mitoscope_kmers_pre", "mitoscope_kmers_suf")),
    "homozygosity": Module("Long stretches in which both copies of a chromosome are the same"),
    "repeats": Module("The length of repeats that can cause a disease", ("strchive_loci",)),
    "severus": Module("Inversions, translocations, and complex rearrangements", ("tandem_repeats_bed",)),
    "modkit": Module("The methylation of imprinted regions in each haplotype", ("imprinted_regions",),
                     why_off="The license of modkit allows its use for research only."),
}


@task_template
def targeted_modules(
    *,
    alignment: AlignedSample,
    untagged_alignment: AlignedSample,
    callset: Callset,
    karyotype: object,
    cnvs: object,
    contigs: Mapping[str, int],
    references: ModuleReferences,
    parameters: ModuleParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Judge what the callers of the whole genome cannot, and retain a module result for every module, also for one that does not run.

    `alignment` has the reads with their haplotypes, `untagged_alignment` has the same reads without them, and `callset` is the phased callset.
    `contigs` holds the length of each contig of the reference.
    `resources` and `images` are keyed by child.
    """
    for value, kind in ((alignment, AlignedSample), (untagged_alignment, AlignedSample), (callset, Callset), (references, ModuleReferences),
                        (parameters, ModuleParameters)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}, not {type(value).__name__}")
    if not alignment.key == untagged_alignment.key == callset.key:
        raise ValueError(f"The alignments are of {alignment.key} and {untagged_alignment.key}, and the callset is of {callset.key}")
    if not karyotype or not cnvs:
        raise ValueError("Provide the karyotype and the CNV callset of the sample")
    skipped = not_assessed(references, parameters)
    running = [module for module in MODULES if module not in skipped]
    resources = child_resources(resources, [*running, "unassessed"])
    images = images or {}
    check_children(images, "images")

    files = [getattr(references, name) for module in running for name in MODULES[module].files]
    modules = CompositeTask(inputs=[alignment.bam, alignment.bai, untagged_alignment.bam, untagged_alignment.bai, callset.vcf, callset.tbi, karyotype, cnvs,
                                    references.fasta, references.fai, *files])

    def add(alias, template, **inputs):
        child = modules.task(template(**inputs, resources=resources[alias], image=images.get(alias)), alias=alias)
        for name, output in child.outputs.items():
            if alias == "unassessed" and name != "versions":
                retained = f"{name}_result"  # Every module has its result under its own name, whoever wrote it.
            else:
                retained = f"{alias}_{name}"
            modules.retain(retained, source=output)

    loci = {
        "locityper": locityper_loci(references.locityper_loci),
        "parakit": parakit_loci(),
        "mitoscope": mitoscope_loci(),
        "homozygosity": homozygosity_loci(contigs),
        "repeats": chosen_repeats(references, parameters.repeats.loci),
        "severus": rearrangement_loci(contigs),
        "modkit": imprinted_loci(references, parameters.modkit.min_studies),
    }
    if "locityper" in running:
        add("locityper", locus_genotypes, sample=alignment, karyotype=karyotype, loci=loci["locityper"], parameters=parameters.locityper,
            panel=Panel(references.fasta, references.fai, references.locityper_kmers, references.locityper_db))
    if "parakit" in running:
        add("parakit", parakit, sample=alignment, parameters=parameters.parakit,
            reference=ParakitReference(references.parakit_graph, references.parakit_nodes, references.parakit_config, references.parakit_clinvar))
    if "mitoscope" in running:
        add("mitoscope", mitoscope, sample=alignment, parameters=parameters.mitoscope,
            reference=MitoscopeReference(references.fasta, references.fai, references.mitoscope_fasta, references.mitoscope_kmers_pre, references.mitoscope_kmers_suf))
    if "homozygosity" in running:
        add("homozygosity", homozygosity, callset=callset, karyotype=karyotype, cnvs=cnvs, contigs=contigs, parameters=parameters.homozygosity)
    if "repeats" in running:
        add("repeats", repeats, alignment=alignment, karyotype=karyotype, reference=RepeatReference(references.fasta, references.fai),
            catalogue=references.repeat_catalogue, parameters=parameters.repeats)
    if "severus" in running:
        # Severus reads the haplotype of a read without its phase set, so it gets the reads without haplotypes.
        add("severus", severus, alignment=untagged_alignment, callset=callset, tandem_repeats=references.tandem_repeats_bed, contigs=contigs,
            parameters=parameters.severus)
    if "modkit" in running:
        add("modkit", modkit, alignment=alignment, karyotype=karyotype, reference=MethylationReference(references.fasta, references.fai),
            regions=references.imprinted, parameters=parameters.modkit)
    # After the callset, because a sample that a quality gate stops must have no result.
    add("unassessed", unassessed_modules, sample=alignment.key.partition(".")[0], after=callset.tbi,
        modules={"never_assessed": UnassessedModule(never_assessed_loci(), "always", NEVER_ASSESSED)}
        | {module: UnassessedModule(loci[module], "switched_off", reason) for module, reason in skipped.items()})
    return modules


def not_assessed(references, parameters):
    """The modules that do not run, each with the reason that its result gives."""
    reasons = {}
    for name, module in MODULES.items():
        if not getattr(parameters, f"with_{name}"):
            reasons[name] = f"The science profile of this pipeline switches this module off. {module.why_off}".strip()
        elif missing := [file for file in module.files if not getattr(references, file)]:
            reasons[name] = f"The reference bundle has no {missing[0]}."
        elif name == "repeats" and not parameters.repeats.loci:
            reasons[name] = "The laboratory has not chosen which repeats to look at."
    return reasons
