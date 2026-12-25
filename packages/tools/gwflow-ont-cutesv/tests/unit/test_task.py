import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_cutesv import CallParameters, Reference, Resources, cutesv_call

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PARAMETERS = {"min_support": 10, "min_mapping_quality": 20, "min_sv_length": 50, "max_sv_length": 100000, "max_cluster_bias_ins": 100,
              "diff_ratio_merging_ins": 0.3, "max_cluster_bias_del": 100, "diff_ratio_merging_del": 0.3}


def build(resources=Resources(), image="/local/example.sif", **changed):
    return cutesv_call(alignment=ALIGNMENT, reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai"),
                          parameters=CallParameters(**PARAMETERS | changed), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_support="auto"), lambda: build(min_support=0), lambda: build(min_mapping_quality=-1),
                              lambda: build(min_sv_length=0), lambda: build(max_sv_length=49), lambda: build(max_cluster_bias_del=0),
                              lambda: build(diff_ratio_merging_ins=1.5), lambda: build(diff_ratio_merging_del=-0.1),
                              lambda: Reference("/bundle/genome.fa", None), lambda: Resources(cores=0), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai,
            "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai"})
        self.assertEqual(set(task.retained), {"vcf", "tbi", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        larger = {name: value + 1 if isinstance(value, int) else value + 0.1 for name, value in PARAMETERS.items()}
        commands = {command(), command(resources=Resources(cores=1)), *(command(**{name: value}) for name, value in larger.items())}
        self.assertEqual(len(commands), len(PARAMETERS) + 2)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))
