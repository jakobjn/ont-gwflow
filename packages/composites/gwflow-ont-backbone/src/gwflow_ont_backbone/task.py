from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_aardvark import Reference, merge_callsets
from gwflow_ont_graph_genotype import GenotypeReference, OpenCalls, PangenomeIndex, choose_windows, graph_genotypes
from gwflow_ont_quality_gate import quality_verdict
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_support_tiers import MergedCalls, support_tiers

from .inputs import BackboneCalls
from .parameters import BackboneParameters
from .resources import child_images, child_resources
from .rules import LIMITATIONS, RULES


@task_template
def backbone(
    *,
    sample: str,
    calls: BackboneCalls,
    alignment: AlignedSample,
    karyotype: object,
    reference: Reference,
    contigs: Mapping[str, int],
    graph: PangenomeIndex,
    parameters: BackboneParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Merge all callsets of a sample into one, in which every variant names its callers and has a tier.

    The calls that do not pass get a second look on a pangenome graph. The callset to use is that of the child `resolve`.
    `sample` is the name in the verdict, `karyotype` is a karyotype document, and `contigs` has the length of each contig of the reference.
    `resources` and `images` are keyed by child. Every file of every child is retained.
    """
    for value, kind in ((calls, BackboneCalls), (alignment, AlignedSample), (reference, Reference), (graph, PangenomeIndex), (parameters, BackboneParameters)):
        if not isinstance(value, kind):
            raise TypeError(f"Expected {kind.__name__}")
    resources, images = child_resources(resources), child_images(images or {})
    key = calls.callsets.key
    if alignment.key != key:
        raise ValueError(f"The alignment is of {alignment.key}, and the callsets are of {key}")
    references = [reference.fasta, reference.fai, reference.tandem_repeats, reference.par_regions]
    composite = CompositeTask(inputs=[*calls.files, alignment.bam, alignment.bai, karyotype, *filter(None, references),
                                      graph.gbz, graph.distances, graph.minimizers, graph.zipcodes, *graph.parts.values()])
    outputs = {}

    def add(alias, template, **inputs):
        child = template(resources=resources[alias], image=images[alias], **inputs)
        outputs[alias] = composite.task(child, alias=alias).outputs
        return outputs[alias]

    merged = add("merge", merge_callsets, callsets=calls.callsets, reference=reference, karyotype=karyotype, parameters=parameters.merge)
    merged_calls = MergedCalls(
        merged=Callset(key, merged["vcf"], merged["tbi"]), mosaic=Callset(key, merged["mosaic_vcf"], merged["mosaic_tbi"]), cnvs=calls.cnvs)
    first = add("tiers", support_tiers, calls=merged_calls, parameters=parameters.tiers)

    # The second look at the calls that do not pass. Then the tiers are given again by the same rule.
    place = GenotypeReference(reference.fasta, reference.fai, contigs, reference.par_regions)
    windows = add("windows", choose_windows, calls=OpenCalls(Callset(key, first["vcf"], first["tbi"]), first["unresolved"]), reference=place,
                  parameters=parameters.windows)
    answers = add("graph", graph_genotypes, windows=windows["windows"], callset=first["vcf"], alignment=alignment, karyotype=karyotype, reference=place,
                  graph=graph, parameters=parameters.graph)
    add("resolve", support_tiers, calls=merged_calls, graph_answers=answers["answers"], parameters=parameters.tiers)
    add("verdict", quality_verdict, sample=sample, gate="second look", metrics=[windows["metrics"], answers["metrics"]], rules=RULES, limitations=LIMITATIONS)

    # A clean-up removes the results of a child that the composite does not retain.
    for alias, files in outputs.items():
        for name in files:
            composite.retain(name if name == alias else f"{alias}_{name}", source=files[name])
    return composite
