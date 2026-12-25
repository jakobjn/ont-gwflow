import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_sniffles2 import CallParameters, Reference, Resources, sniffles2_call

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
