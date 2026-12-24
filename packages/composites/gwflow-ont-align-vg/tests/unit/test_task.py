import unittest

from gwflow_ont_align_vg import IndexedGraph, SamplingParameters, align_vg
from gwflow_ont_samples import SampleReads

ONE = {"cores": 2, "memory": "2g", "walltime": "01:00:00"}
RESOURCES = {"count": ONE | {"kmc_memory": 2}, "sample": ONE, "map": ONE}


def build(**options):
    return align_vg(**{
        "reads": SampleReads("S1", {"R1": "/reads/R1/reads.bam"}),
        "graph": IndexedGraph("/graphs/graph.gbz", "/bundle/graph.hapl", "/bundle/genome.fa.fai"),
        "parameters": SamplingParameters(16), "resources": RESOURCES, "images": dict.fromkeys(RESOURCES, "/local/example.sif"),
    } | options)


class AlignTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: IndexedGraph("graph.gbz", "", "genome.fa.fai"), lambda: build(resources={}),
            lambda: build(resources=RESOURCES | {"other": ONE}), lambda: build(images={"other": "/local/example.sif"}),
            lambda: build(images=dict.fromkeys(RESOURCES, "relative.sif")),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for wrong in ({"graph": "graph.gbz"}, {"reads": "reads.bam"}, {"parameters": 16}, {"resources": RESOURCES | {"map": ONE | {"queue": "fast"}}},
                      {"resources": RESOURCES | {"count": ONE}}):
            with self.subTest(wrong=wrong), self.assertRaises(TypeError):
                build(**wrong)

    def test_exposed_outputs(self):
        self.assertEqual(set(build().retained), {"bam", "bai", "versions", "count_versions", "sample_versions"})
