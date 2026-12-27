from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_karyotype import KaryotypeParameters, NotMeasured, WindowDepths, karyotype
from gwflow_ont_minimap2 import AlignParameters, ReferenceIndex, minimap2_align
from gwflow_ont_mosdepth import DepthParameters, mosdepth_windows
from gwflow_ont_quality_gate import quality_gate, quality_verdict
from gwflow_ont_read_qc import RunMetrics, read_qc
from gwflow_ont_samples import AlignedSample, SampleReads
from gwflow_ont_verifybamid2 import ContaminationPanel, verifybamid2_contamination

from .inputs import PANEL, GateReferences
from .parameters import GateParameters
from .resources import CHILDREN, check_children, child_resources
from .rules import LIMITATIONS, alignment_rules

# The metric of each child that does not run if the references lack its files.
MEASURED = {"contamination": "contamination", "depth": "mean_depth"}
# The outputs that callers read keep the name that the child gives them. The others get the alias of the child in front.
NAMES = "bam", "bai", "karyotype", "verdict"


@task_template
def gated_alignment(
    *,
    reads: SampleReads,
    read_metrics: RunMetrics,
    index: ReferenceIndex,
    references: GateReferences,
    alignment: AlignParameters,
    parameters: GateParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Align a sample with minimap2, judge the result, and fail if it cannot be used.

    The verdict is retained in both cases. Whatever reads an output of this Task waits for the gate. The identity of
    the sample is not verified, and the verdict says so. `resources` and `images` are keyed by child.
    """
    if not isinstance(references, GateReferences) or not isinstance(parameters, GateParameters):
        raise TypeError("Expected GateReferences and GateParameters")
    skipped = missing_files(references)
    resources = child_resources(resources, [child for child in CHILDREN if child not in skipped])
    images = images or {}
    check_children(images, "images")

    used = [references.fasta, references.fai, *references.panel, references.depth_regions]
    gated = CompositeTask(inputs=[*reads.runs.values(), *read_metrics.runs.values(), index.mmi, *filter(None, used)])
    children = {}

    def add(alias, template, **inputs):
        children[alias] = gated.task(template(**inputs, resources=resources[alias], image=images.get(alias)), alias=alias)
        return children[alias].outputs

    aligned = add("align", minimap2_align, reads=reads, index=index, parameters=alignment)
    sample = AlignedSample(reads.key, aligned["bam"], aligned["bai"])
    checks = [add("read_qc", read_qc, metrics=read_metrics, alignment=sample)]
    if "contamination" not in skipped:
        checks.append(add("contamination", verifybamid2_contamination, alignment=sample,
                          panel=ContaminationPanel(*references.panel, references.fasta, references.fai)))
    if "depth" in skipped:
        depths = NotMeasured(skipped["depth"])
    else:
        checks.append(add("depth", mosdepth_windows, alignment=sample, windows=references.depth_regions,
                          parameters=DepthParameters(parameters.min_depth_mapping_quality)))
        depths = WindowDepths(checks[-1]["windows"])
    checks.append(add("karyotype", karyotype, depths=depths,
                      parameters=KaryotypeParameters(parameters.max_copy_deviation, parameters.min_karyotype_depth,
                                                     parameters.karyotype_bin_size, parameters.karyotype_bin_quantile)))
    judged = add("verdict", quality_verdict, sample=reads.key, gate="alignment", metrics=[check["metrics"] for check in checks],
                 rules=alignment_rules(parameters), limitations=LIMITATIONS,
                 not_measured={MEASURED[child]: reason for child, reason in skipped.items()})
    # A flag can show that the number of chromosomes is not normal, so the job log names none.
    add("gate", quality_gate, verdict=judged["verdict"], private=True)

    # A clean-up removes the results of a child that the composite does not retain.
    for alias, child in children.items():
        for name in child.outputs:
            gated.retain(name if name in NAMES else f"{alias}_{name}", source=child.outputs[name])
    return gated


def missing_files(references):
    """The children that cannot run, because the references lack their files, each with that reason."""
    needed = {"contamination": (", ".join(PANEL), references.panel), "depth": ("depth_regions", references.depth_regions)}
    return {child: f"The reference bundle has no {names}." for child, (names, files) in needed.items() if not files}
