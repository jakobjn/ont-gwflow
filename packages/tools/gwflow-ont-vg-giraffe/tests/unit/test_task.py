import unittest

from gwflow_ont_samples import SampleReads
from gwflow_ont_vg_giraffe import (
    CountResources, GraphReference, Resources, SamplingInputs, SamplingParameters, giraffe_index, giraffe_surject, kmc_count, vg_haplotypes, vg_index,
)

READS = SampleReads("S1", {"R1": "/reads/R1/reads.bam", "R2": "/reads/R2/reads.bam"})
GRAPH = GraphReference("/graphs/a graph.gbz", "/bundle/genome.fa.fai")
SAMPLING = SamplingInputs("/graphs/a graph.gbz", "/bundle/graph.hapl", "/counts/kmers.kff")
SMALL, LARGE = Resources(2, "2g", "01:00:00"), Resources(2, "4g", "02:00:00")
SMALL_COUNT, LARGE_COUNT = CountResources(2, "3g", "01:00:00", kmc_memory=2), CountResources(2, "4g", "02:00:00", kmc_memory=2)


def build(factory, **options):
    inputs = {vg_index: {"graph": GRAPH}, giraffe_index: {"graph": GRAPH}, kmc_count: {"reads": READS}, giraffe_surject: {"reads": READS, "graph": GRAPH},
              vg_haplotypes: {"inputs": SAMPLING, "parameters": SamplingParameters(16)}}[factory]
    return factory(**inputs | {"image": "/local/example.sif"} | options)


def commands(factory, **options):
    return [target.spec for target in build(factory, **options).targets.values()]


class VgTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: GraphReference("", "genome.fa.fai"), lambda: GraphReference("graph.gbz", None),
            lambda: SamplingInputs("graph.gbz", "graph.hapl", ""), lambda: SamplingParameters(0), lambda: SamplingParameters("16"),
            lambda: Resources(0, "1g", "01:00:00"), lambda: CountResources(2, "3g", "01:00:00", kmc_memory=1),
            lambda: build(vg_index, image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for factory, wrong in ((kmc_count, {"resources": SMALL}), (kmc_count, {"reads": "reads.bam"}),
                               (vg_haplotypes, {"parameters": 16}), (vg_index, {"graph": "graph.gbz"})):
            with self.subTest(factory=factory.__name__), self.assertRaises(TypeError):
                build(factory, **wrong)

    def test_staged_inputs_and_results(self):
        reads = {"R1.bam": "/reads/R1/reads.bam", "R2.bam": "/reads/R2/reads.bam"}
        expected = {
            vg_index: ({"graph.gbz": GRAPH.gbz, "genome.fa.fai": GRAPH.fai}, {"haplotype_index", "samples", "versions"}),
            giraffe_index: ({"graph.gbz": GRAPH.gbz, "genome.fa.fai": GRAPH.fai}, {"distances", "minimizers", "zipcodes", "versions"}),
            kmc_count: (reads, {"kmers", "versions"}),
            vg_haplotypes: ({"graph.gbz": SAMPLING.gbz, "graph.hapl": SAMPLING.haplotype_index, "kmers.kff": SAMPLING.kmers},
                            {"graph", "versions"}),
        }
        for factory, (staged, retained) in expected.items():
            with self.subTest(factory=factory.__name__):
                target, = build(factory).targets.values()
                self.assertEqual(str(target.image), "/local/example.sif")
                self.assertEqual(target.stage_as, staged)
                self.assertEqual(set(build(factory).retained), retained)
        task = build(giraffe_surject)
        self.assertEqual(set(task.targets), {"index", "map"})
        self.assertLessEqual(reads.items(), task.targets["map"].stage_as.items())
        self.assertEqual(set(task.retained), {"bam", "bai", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        small, large = {kmc_count: SMALL_COUNT}, {kmc_count: LARGE_COUNT}
        for factory in (vg_index, giraffe_index, kmc_count, vg_haplotypes, giraffe_surject):
            with self.subTest(factory=factory.__name__):
                command = commands(factory, resources=small.get(factory, SMALL))
                self.assertEqual(command, commands(factory, resources=large.get(factory, LARGE)))
                self.assertNotEqual(command, commands(factory))
        self.assertNotEqual(commands(vg_haplotypes), commands(vg_haplotypes, parameters=SamplingParameters(4)))
        self.assertNotEqual(commands(kmc_count, resources=SMALL_COUNT),
                            commands(kmc_count, resources=CountResources(2, "3g", "01:00:00", kmc_memory=3)))
