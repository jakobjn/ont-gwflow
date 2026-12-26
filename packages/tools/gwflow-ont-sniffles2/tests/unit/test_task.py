import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_sniffles2 import CallParameters, JointResources, Reference, Resources, sniffles2_call, sniffles2_joint

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PARAMETERS = {"min_support": "auto", "min_mapping_quality": 20, "min_sv_length": 50}


def build(resources=Resources(), image="/local/example.sif", **changed):
    return sniffles2_call(alignment=ALIGNMENT, reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/repeats.bed"),
                          parameters=CallParameters(**PARAMETERS | changed), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_support="some"), lambda: build(min_support=0), lambda: build(min_mapping_quality=-1),
                              lambda: build(min_sv_length=0), lambda: build(min_sv_length="~50"),
                              lambda: Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", None),
                              lambda: Resources(cores=0), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai,
            "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai", "repeats.bed": "/bundle/repeats.bed"})
        self.assertEqual(set(task.retained), {"vcf", "tbi", "snf", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        commands = {command(), command(resources=Resources(cores=1)), command(min_support=3), command(min_mapping_quality=30), command(min_sv_length=40)}
        self.assertEqual(len(commands), 5)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))


class JointTests(unittest.TestCase):
    REFERENCE = Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/repeats.bed")

    def build(self, candidates={"S1": "/a/sv.snf", "S2": "/b/sv.snf", "S3": "/c/sv.snf"}, **options):
        return sniffles2_joint(candidates=candidates, reference=self.REFERENCE, image="/local/example.sif", **options)

    def test_validate_before_submission(self):
        for candidates in ({}, {"S1": "/a/sv.snf"}, {"S1": "/a/sv.snf", "S2": None}):
            with self.subTest(candidates), self.assertRaises(ValueError):
                self.build(candidates)
        for invalid in (lambda: self.build(["/a/sv.snf", "/b/sv.snf"]), lambda: self.build(resources=Resources())):
            with self.assertRaises(TypeError):
                invalid()

    def test_staged_inputs_and_results(self):
        task = self.build()
        self.assertEqual(task.targets["joint"].stage_as, {
            "0.snf": "/a/sv.snf", "1.snf": "/b/sv.snf", "2.snf": "/c/sv.snf", "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai"})
        self.assertEqual(set(task.retained), {"vcf", "tbi", "versions"})

    def test_the_names_and_the_cores_change_the_command(self):
        commands = {task.targets["joint"].spec for task in (
            self.build(), self.build({"S4": "/a/sv.snf", "S2": "/b/sv.snf", "S3": "/c/sv.snf"}), self.build(resources=JointResources(cores=1)))}
        self.assertEqual(len(commands), 3)
