import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_svpg import CallParameters, Reference, Resources, svpg_call

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PARAMETERS = {"min_support": 2, "min_mapping_quality": 20, "min_sv_length": 50, "max_sv_length": 100000}


def build(resources=Resources(), image="/local/example.sif", **changed):
    return svpg_call(alignment=ALIGNMENT, reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/graph.gfa.gz"),
                     parameters=CallParameters(**PARAMETERS | changed), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_support="auto"), lambda: build(min_support=0), lambda: build(min_mapping_quality=-1),
                              lambda: build(min_sv_length=0), lambda: build(max_sv_length=49),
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
            "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai", "graph": "/bundle/graph.gfa.gz"})
        self.assertEqual(set(task.retained), {"vcf", "tbi", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        commands = {command(), command(resources=Resources(cores=1)), *(command(**{name: value + 1}) for name, value in PARAMETERS.items())}
        self.assertEqual(len(commands), len(PARAMETERS) + 2)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))
