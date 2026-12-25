import unittest

from gwflow_ont_giab_reset import AlignedRun, DepthParameters, GenomeRuns, Reference, Resources, giab_reads

RUN = AlignedRun("run-1", "/reads/calls.sorted.bam", "md5:" + "0" * 32)


def build(resources=Resources(), image="/local/example.sif", runs=None, **changed):
    return giab_reads(genome=GenomeRuns("HG001", {"R1": RUN} if runs is None else runs), reference=Reference("/bundle/genome.fa"),
                      parameters=DepthParameters(**{"depth": 30, "seed": 1, "min_read_quality": 9} | changed), resources=resources, image=image)


class ResetTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(depth=0), lambda: build(depth=float("inf")), lambda: build(depth="30"), lambda: build(seed=-1),
                              lambda: build(seed=1.0), lambda: build(min_read_quality=-1), lambda: build(runs={}), lambda: Resources(cores=0),
                              lambda: build(image="relative.sif"), lambda: Reference(None), lambda: AlignedRun("run-1", "a.bam", "0" * 32)):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for missing in ("depth", "seed"):
            with self.subTest(missing=missing), self.assertRaises(TypeError):
                DepthParameters(**{name: value for name, value in {"depth": 30, "seed": 1, "min_read_quality": 9.0}.items() if name != missing})

    def test_targets_and_results(self):
        task = build(runs={"R1": RUN, "R2": AlignedRun("run-2", "/reads/other.bam", "sha256:" + "1" * 64)})
        self.assertEqual(set(task.targets), {"reset_R1", "reset_R2", "downsample"})
        self.assertEqual(set(task.retained), {"reads_R1", "reads_R2", "depth", "versions"})
        self.assertEqual({str(target.image) for target in task.targets.values()}, {"/local/example.sif"})

    def test_a_new_depth_or_seed_keeps_the_reset_reads(self):
        reset, downsample = (build().targets[name].spec for name in ("reset_R1", "downsample"))
        for changed in ({"depth": 20}, {"seed": 2}, {"min_read_quality": 10}):
            with self.subTest(changed=changed):
                self.assertEqual(build(**changed).targets["reset_R1"].spec, reset)
                self.assertNotEqual(build(**changed).targets["downsample"].spec, downsample)
