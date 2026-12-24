from collections.abc import Mapping
from pathlib import Path

from gwflow import CompositeTask, task_template
from gwflow_ont_samples import SampleReads
from gwflow_ont_vg_giraffe import GraphReference, SamplingInputs, giraffe_surject, kmc_count, vg_haplotypes

from .inputs import IndexedGraph
from .parameters import SamplingParameters
from .resources import check_children, child_resources


@task_template
def align_vg(
    *,
    reads: SampleReads,
    graph: IndexedGraph,
    parameters: SamplingParameters,
    resources: Mapping[str, Mapping[str, object]],
    images: Mapping[str, str | Path | None] | None = None,
) -> CompositeTask:
    """Expose one sorted and indexed alignment of a sample on GRCh38, mapped to a graph of the haplotypes that fit it best.

    `resources` and `images` are keyed by child.
    """
    if not isinstance(reads, SampleReads) or not isinstance(graph, IndexedGraph):
        raise TypeError("Expected SampleReads and IndexedGraph")
    resources = child_resources(resources)
    images = images or {}
    check_children(images, "images")

    def options(child):
        return {"resources": resources[child], "image": images.get(child)}

    task = CompositeTask(inputs=[*reads.runs.values(), graph.gbz, graph.haplotype_index, graph.fai])
    count = task.task(kmc_count(reads=reads, **options("count")), alias="count")
    sampling = SamplingInputs(graph.gbz, graph.haplotype_index, count.outputs["kmers"])
    sample = task.task(vg_haplotypes(inputs=sampling, parameters=parameters, **options("sample")), alias="sample")
    sampled = GraphReference(sample.outputs["graph"], graph.fai)
    alignment = task.task(giraffe_surject(reads=reads, graph=sampled, **options("map")), alias="map")

    for name in ("bam", "bai", "versions"):
        task.retain(name, source=alignment.outputs[name])
    task.retain("count_versions", source=count.outputs["versions"])
    task.retain("sample_versions", source=sample.outputs["versions"])
    return task
