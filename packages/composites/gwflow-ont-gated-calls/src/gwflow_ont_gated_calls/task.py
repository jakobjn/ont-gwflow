from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_call_qc import SampleCalls, count_calls
from gwflow_ont_cnv_evidence import cnv_evidence
from gwflow_ont_deepvariant import deepvariant
from gwflow_ont_longcalld import longcalld_call
from gwflow_ont_quality_gate import quality_gate, quality_verdict
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sv_evidence import sv_evidence

from .inputs import CallReferences
from .parameters import CallerParameters, GateParameters
from .resources import child_images, child_resources
from .rules import LIMITATIONS, call_rules

# The children that judge the callsets. Their results have a folder of their own, so this composite can share a folder with the gated alignment.
CHECKS = "counts", "verdict", "gate"


@task_template
def gated_calls(
    *,
    sample: str,
    alignment: AlignedSample,
    karyotype: object,
    references: CallReferences,
    callers: CallerParameters,
    parameters: GateParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Call the variants of a sample with every caller, judge all callsets together, and fail if they cannot be from a usable human sample.

    The verdict and every file of every caller are retained in both cases. Whatever reads an output of this Task waits for the gate.
    `sample` is the name in the verdict. `resources` and `images` are keyed by child, and by its children for `sv` and `cnv`.
    """
    if not isinstance(alignment, AlignedSample) or not isinstance(references, CallReferences):
        raise TypeError("Expected AlignedSample and CallReferences")
    if not isinstance(callers, CallerParameters) or not isinstance(parameters, GateParameters):
        raise TypeError("Expected CallerParameters and GateParameters")
    resources, images = child_resources(resources), child_images(images or {})

    gated = CompositeTask(inputs=[alignment.bam, alignment.bai, karyotype, *references.files])
    children = {}

    def add(alias, template, **inputs):
        options = {"images" if alias in ("sv", "cnv") else "image": images[alias]}
        folder = f"calls/{alias}" if alias in CHECKS else alias
        children[alias] = gated.task(template(**inputs, resources=resources[alias], **options), alias=alias, result_dir=folder)
        return children[alias].outputs

    small = add("deepvariant", deepvariant, alignment=alignment, reference=references.deepvariant, karyotype=karyotype, parameters=callers.deepvariant)
    phased = add("longcalld", longcalld_call, alignment=alignment, reference=references.longcalld, parameters=callers.longcalld)
    structural = add("sv", sv_evidence, alignment=alignment, longcalld=Callset(alignment.key, phased["sv_vcf"], phased["sv_tbi"]),
                     karyotype=karyotype, references=references.sv, parameters=callers.sv)
    copies = add("cnv", cnv_evidence, alignment=alignment, karyotype=karyotype, references=references.cnv, parameters=callers.cnv,
                 small_variants=Callset(alignment.key, small["vcf"], small["tbi"]))

    calls = SampleCalls(deepvariant_vcf=small["vcf"], deepvariant_gvcf=small["gvcf"], longcalld_small_vcf=phased["small_vcf"],
                        longcalld_mosaic_vcf=phased["mosaic_vcf"], sv_vcf=structural["consensus_vcf"], cnvs=copies["cnvs"])
    counted = add("counts", count_calls, calls=calls, karyotype=karyotype, fai=references.deepvariant.fai,
                  par_regions=references.deepvariant.par_regions, parameters=parameters.counting)
    judged = add("verdict", quality_verdict, sample=sample, gate="variant calling", metrics=[counted["metrics"]], rules=call_rules(parameters),
                 limitations=LIMITATIONS)
    # A flag can show that the parents are related, so the job log names none.
    add("gate", quality_gate, verdict=judged["verdict"], private=True)

    # A clean-up removes the results of a child that the composite does not retain.
    for alias, child in children.items():
        for name in child.outputs:
            gated.retain(name if name == alias else f"{alias}_{name}", source=child.outputs[name])
    return gated
