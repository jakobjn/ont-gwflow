from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_cutesv import Reference as CutesvReference
from gwflow_ont_cutesv import cutesv_call
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sniffles2 import Reference as Sniffles2Reference
from gwflow_ont_sniffles2 import sniffles2_call
from gwflow_ont_sv_consensus import Reference as ConsensusReference
from gwflow_ont_sv_consensus import SvCallsets, sv_consensus
from gwflow_ont_svpg import Reference as SvpgReference
from gwflow_ont_svpg import svpg_call

from .inputs import SvReferences
from .parameters import SvParameters
from .resources import child_images, child_resources


@task_template
def sv_evidence(
    *,
    alignment: AlignedSample,
    longcalld: Callset,
    karyotype: object,
    references: SvReferences,
    parameters: SvParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Call the structural variants of a sample with Sniffles2, cuteSV, and SVPG, and combine them with those of longcallD.

    `longcalld` is the callset that the pipeline already has, and `karyotype` a karyotype document. `resources` and `images` are keyed by
    child. Every file of every child is retained.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(longcalld, Callset):
        raise TypeError("Expected AlignedSample and Callset")
    if not isinstance(references, SvReferences) or not isinstance(parameters, SvParameters):
        raise TypeError("Expected SvReferences and SvParameters")
    resources, images = child_resources(resources), child_images(images or {})
    fasta, fai = references.fasta, references.fai

    evidence = CompositeTask(inputs=[*filter(None, (
        alignment.bam, alignment.bai, longcalld.vcf, longcalld.tbi, karyotype, fasta, fai, references.tandem_repeats, references.graph,
        references.par_regions))])
    outputs = {}

    def add(alias, template, **inputs):
        child = template(alignment=alignment, parameters=getattr(parameters, alias), resources=resources[alias], image=images[alias], **inputs)
        outputs[alias] = evidence.task(child, alias=alias).outputs

    add("sniffles2", sniffles2_call, reference=Sniffles2Reference(fasta, fai, references.tandem_repeats))
    add("cutesv", cutesv_call, reference=CutesvReference(fasta, fai))
    add("svpg", svpg_call, reference=SvpgReference(fasta, fai, references.graph))
    callsets = {caller: Callset(alignment.key, calls["vcf"], calls["tbi"]) for caller, calls in outputs.items()}
    add("consensus", sv_consensus, callsets=SvCallsets(**callsets, longcalld=longcalld), karyotype=karyotype,
        reference=ConsensusReference(fasta, fai, references.par_regions))

    # A clean-up removes the results of a child that the composite does not retain.
    for alias, files in outputs.items():
        for name in files:
            evidence.retain(f"{alias}_{name}", source=files[name])
    return evidence
