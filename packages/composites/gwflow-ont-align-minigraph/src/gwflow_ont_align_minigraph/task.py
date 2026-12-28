from collections.abc import Mapping

from gwflow import CompositeTask, task_template
from gwflow_ont_minigraph import AlignParameters, gaf_projection, minigraph_align
from gwflow_ont_samples import SampleReads

from .inputs import SvGraph
from .parameters import ArmParameters
from .resources import check_children, child_resources


@task_template
def align_minigraph(
    *,
    reads: SampleReads,
    graph: SvGraph,
    parameters: ArmParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, object] | None = None,
) -> CompositeTask:
    """Align the runs of a sample to an SV graph, and retain the alignment and its metrics.

    With the projection on, also retain the sample's alignment on GRCh38. `resources` and `images` are keyed by child.
    """
    if not isinstance(reads, SampleReads) or not isinstance(graph, SvGraph) or not isinstance(parameters, ArmParameters):
        raise TypeError("Expected SampleReads, SvGraph, and ArmParameters")
    projection = parameters.projection
    if projection and (graph.index is None or graph.fai is None):
        raise ValueError("The projection needs the index of the graph and the FASTA index of the reference")
    resources = child_resources(resources, ["align", "project"] if projection else ["align"])
    images = images or {}
    check_children(images, "images")

    inputs = [*reads.runs.values(), graph.gfa]
    if projection:
        inputs += [graph.index.xg, graph.index.segments, graph.index.contigs, graph.fai]
    arm = CompositeTask(inputs=inputs)
    aligned = arm.task(
        minigraph_align(reads=reads, gfa=graph.gfa, parameters=AlignParameters(parameters.preset),
                        resources=resources["align"], image=images.get("align")),
        alias="align",
    )
    arm.retain("gaf", source=aligned.outputs["gaf"])
    arm.retain("metrics", source=aligned.outputs["metrics"])
    arm.retain("versions", source=aligned.outputs["versions"])
    if projection:
        projected = arm.task(
            gaf_projection(reads=reads, gaf=aligned.outputs["gaf"], index=graph.index, fai=graph.fai,
                           resources=resources["project"], image=images.get("project")),
            alias="project",
        )
        arm.retain("bam", source=projected.outputs["bam"])
        arm.retain("bai", source=projected.outputs["bai"])
        arm.retain("projection_metrics", source=projected.outputs["metrics"])
        arm.retain("projection_versions", source=projected.outputs["versions"])
    return arm
