from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_cnv_merge import merge_cnvs
from gwflow_ont_cnvpytor import SexChromosomeReference, cnvpytor_calls
from gwflow_ont_mosdepth import mosdepth_bins
from gwflow_ont_qdnaseq import qdnaseq_calls
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_spectre import BinDepths, spectre_calls

from .inputs import CnvReferences
from .parameters import CnvParameters
from .resources import CHILDREN, check_children, child_resources


@task_template
def cnv_evidence(
    *,
    alignment: AlignedSample,
    karyotype: object,
    references: CnvReferences,
    parameters: CnvParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
    small_variants: Callset | None = None,
) -> CompositeTask:
    """Call large copy-number variants from the depth of an alignment with up to three callers, and retain one callset.

    QDNAseq and Spectre judge chr1 to chr22, and CNVpytor chrX and chrY. The job of CNVpytor reads the expected copies from `karyotype`, so the
    plan is the same for every sample. Only Spectre needs `small_variants`. `resources` and `images` are keyed by child.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(references, CnvReferences) or not isinstance(parameters, CnvParameters):
        raise TypeError("Expected AlignedSample, CnvReferences, and CnvParameters")
    if not karyotype:
        raise ValueError("Provide the karyotype document of the sample")
    if parameters.with_spectre and small_variants is None:
        raise ValueError("Spectre needs small variants with their share of reads")
    skipped = not_assessed(references, parameters)
    unused = {*skipped} if parameters.with_spectre else {*skipped, "coverage"}
    resources = child_resources(resources, [child for child in CHILDREN if child not in unused])
    images = images or {}
    check_children(images, "images")

    used = [references.fasta, references.fai, references.qdnaseq_bins, references.par_regions]
    if parameters.with_spectre:
        used += [small_variants.vcf, small_variants.tbi]
    evidence = CompositeTask(inputs=[alignment.bam, alignment.bai, karyotype, *filter(None, used)])
    children = {}

    def add(alias, template, **inputs):
        children[alias] = evidence.task(template(**inputs, resources=resources[alias], image=images.get(alias)), alias=alias)
        return children[alias].outputs

    calls = {}
    if parameters.with_spectre:
        depth = add("coverage", mosdepth_bins, alignment=alignment, bin_size=parameters.spectre.bin_size, parameters=parameters.coverage)
        calls["spectre"] = add("spectre", spectre_calls, depths=BinDepths(depth["bins"], depth["summary"]), small_variants=small_variants,
                               fasta=references.fasta, fai=references.fai, parameters=parameters.spectre)["calls"]
    if "qdnaseq" not in skipped:
        calls["qdnaseq"] = add("qdnaseq", qdnaseq_calls, alignment=alignment, bins=references.qdnaseq_bins, parameters=parameters.qdnaseq)["calls"]
    if "cnvpytor" not in skipped:
        calls["cnvpytor"] = add("cnvpytor", cnvpytor_calls, alignment=alignment, karyotype=karyotype,
                                reference=SexChromosomeReference(references.fasta, references.fai, references.par_regions),
                                parameters=parameters.cnvpytor)["calls"]
    add("merge", merge_cnvs, calls=calls, not_assessed=skipped, fai=references.fai, parameters=parameters.merge)

    # Callers of this composite read the merged callset, so its outputs keep their names. The others get the alias of the child in front.
    for alias, child in children.items():
        for name in child.outputs:
            evidence.retain(name if alias == "merge" and name != "versions" else f"{alias}_{name}", source=child.outputs[name])
    return evidence


def not_assessed(references, parameters):
    """The callers that do not run, each with the reason that the callset gives."""
    reasons = {}
    if not parameters.with_spectre:
        reasons["spectre"] = "Spectre is switched off. Its license is not cleared for clinical use."
    for caller, name in (("qdnaseq", "qdnaseq_bins"), ("cnvpytor", "par_regions")):
        if not getattr(references, name):
            reasons[caller] = f"The reference bundle has no {name}."
    return reasons
