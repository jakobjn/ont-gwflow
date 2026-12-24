import unittest

from gwflow_ont_minimap2 import (
    AlignParameters, AlignResources, IndexParameters, ReferenceFasta, ReferenceIndex, Resources, minimap2_align, minimap2_index,
)
from gwflow_ont_samples import SampleReads


def build(preset="lr:hq", resources=Resources(), **options):
    return minimap2_index(reference=ReferenceFasta("a genome.fa"), parameters=IndexParameters(preset),
                          resources=resources, **({"image": "/local/example.sif"} | options))


class IndexTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: build("lr:hq -k 5"), lambda: build(""), lambda: build(image="relative.sif"),
            lambda: ReferenceFasta(""), lambda: ReferenceFasta("genome.fa.gz"),
            lambda: Resources(cores=0), lambda: Resources(cores="3"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_staged_input_and_results(self):
        task = build()
        for target in task.targets.values():
            self.assertEqual(str(target.image), "/local/example.sif")
            self.assertEqual(target.stage_as, {"genome.fa": "a genome.fa"})
        self.assertEqual(set(task.retained), {"minimap2_index", "fai", "dict", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        def commands(*args, **options):
            return [target.spec for target in build(*args, **options).targets.values()]

        self.assertNotEqual(commands(), commands("map-ont"))
        self.assertNotEqual(commands(), commands(resources=Resources(cores=1)))
        self.assertEqual(commands(), commands(resources=Resources(memory="20g", walltime="02:00:00")))


def align(runs=("R1", "R2"), preset="lr:hq", index_preset=None, **options):
    return minimap2_align(reads=SampleReads("S1", {run: f"/reads/{run}/reads.bam" for run in runs}),
                          index=ReferenceIndex("/bundle/genome.mmi", index_preset or preset),
                          parameters=AlignParameters(preset), **({"image": "/local/example.sif"} | options))


class AlignTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: align(preset="sr"), lambda: align(index_preset="map-ont"), lambda: align(runs=()),
            lambda: align(image="relative.sif"), lambda: SampleReads("S1", {"R1": None}), lambda: SampleReads("", {"R1": "a.bam"}),
            lambda: AlignResources(cores=0),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            align(resources=Resources())

    def test_each_run_is_aligned_by_its_own_job(self):
        task = align()
        self.assertEqual(set(task.targets), {"align_R1", "align_R2", "merge"})
        for run in ("R1", "R2"):
            self.assertEqual(task.targets[f"align_{run}"].stage_as,
                             {"reads.bam": f"/reads/{run}/reads.bam", "genome.mmi": "/bundle/genome.mmi"})
        self.assertEqual(set(task.retained), {"bam", "bai", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        def commands(**options):
            return [target.spec for target in align(**options).targets.values()]

        self.assertNotEqual(commands(), commands(preset="map-ont"))
        self.assertNotEqual(commands(), commands(resources=AlignResources(cores=8)))
        self.assertEqual(commands(), commands(resources=AlignResources(memory="60g", walltime="48:00:00")))
