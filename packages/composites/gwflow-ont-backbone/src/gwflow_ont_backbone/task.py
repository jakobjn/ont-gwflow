from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_aardvark import Reference, merge_callsets
from gwflow_ont_samples import Callset
from gwflow_ont_support_tiers import MergedCalls, support_tiers

from .inputs import BackboneCalls
from .parameters import BackboneParameters
from .resources import child_images, child_resources


@task_template
def backbone(
    *,
    calls: BackboneCalls,
    karyotype: object,
    reference: Reference,
    parameters: BackboneParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Merge all callsets of a sample into one, in which every variant names its callers and has a tier.

    `karyotype` is a karyotype document. `resources` and `images` are keyed by child. Every file of every child is retained.
    """
    if not isinstance(calls, BackboneCalls) or not isinstance(reference, Reference) or not isinstance(parameters, BackboneParameters):
        raise TypeError("Expected BackboneCalls, Reference, and BackboneParameters")
    resources, images = child_resources(resources), child_images(images or {})
    key = calls.callsets.key
    references = [reference.fasta, reference.fai, reference.tandem_repeats, reference.par_regions]
    composite = CompositeTask(inputs=[*calls.files, karyotype, *filter(None, references)])
    outputs = {}

    def add(alias, template, **inputs):
        child = template(parameters=getattr(parameters, alias), resources=resources[alias], image=images[alias], **inputs)
        outputs[alias] = composite.task(child, alias=alias).outputs

    add("merge", merge_callsets, callsets=calls.callsets, reference=reference, karyotype=karyotype)
    merged = outputs["merge"]
    add("tiers", support_tiers, calls=MergedCalls(
        merged=Callset(key, merged["vcf"], merged["tbi"]), mosaic=Callset(key, merged["mosaic_vcf"], merged["mosaic_tbi"]), cnvs=calls.cnvs))

    # A clean-up removes the results of a child that the composite does not retain.
    for alias, files in outputs.items():
        for name in files:
            composite.retain(f"{alias}_{name}", source=files[name])
    return composite
