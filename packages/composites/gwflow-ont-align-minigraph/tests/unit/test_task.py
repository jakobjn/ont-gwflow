import unittest

from gwflow_ont_align_minigraph import ArmParameters, SvGraph, align_minigraph
from gwflow_ont_minigraph import GraphIndex
from gwflow_ont_samples import SampleReads

ONE = {"cores": 2, "memory": "8g", "walltime": "01:00:00"}
GRAPH = SvGraph("/graph/hprc.gfa.gz", GraphIndex("/graph/a.xg", "/graph/a.tsv", "/graph/b.tsv"), "/bundle/genome.fa.fai")
RESULTS = {"gaf", "metrics", "versions"}


def build(projection=True, preset="lr", graph=GRAPH, resources={"align": ONE, "project": ONE}, **options):
    return align_minigraph(reads=SampleReads("S1", {"R1": "/reads/R1.bam"}), graph=graph,
                           parameters=ArmParameters(preset, projection), resources=resources,
                           **{"images": {"align": "/local/a.sif", "project": "/local/b.sif"}} | options)


class ArmTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: build(preset="asm"), lambda: SvGraph(""), lambda: build(graph=SvGraph("a.gfa")),
            lambda: build(graph=SvGraph("a.gfa", GRAPH.index)),
            lambda: build(resources={"align": ONE}), lambda: build(resources={"project": ONE}, projection=False),
            lambda: build(resources={"align": ONE, "project": ONE, "call": ONE}), lambda: build(images={"minigraph": "/local/a.sif"}),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: ArmParameters("lr", "off"), lambda: build(graph="a.gfa"),
                              lambda: build(resources={"align": ONE | {"partition": "gpu"}, "project": ONE})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_the_projection_adds_the_alignment_on_grch38(self):
        self.assertEqual(set(build().retained), RESULTS | {"bam", "bai", "projection_metrics", "projection_versions"})

    def test_without_the_projection_the_arm_needs_only_the_graph(self):
        for graph in (GRAPH, SvGraph(GRAPH.gfa)):
            arm = build(projection=False, graph=graph)
            self.assertEqual(set(arm.retained), RESULTS)
            self.assertEqual(arm.inputs, ["/reads/R1.bam", "/graph/hprc.gfa.gz"])

    def test_a_site_profile_may_keep_or_drop_the_resources_of_a_projection_that_is_off(self):
        for resources in ({"align": ONE, "project": ONE}, {"align": ONE}):
            self.assertEqual(set(build(projection=False, resources=resources).retained), RESULTS)
