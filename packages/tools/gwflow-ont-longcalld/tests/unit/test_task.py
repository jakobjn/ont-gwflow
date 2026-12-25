import unittest

from gwflow_ont_longcalld import CallParameters, Reference, Resources, longcalld_call
from gwflow_ont_samples import AlignedSample

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PARAMETERS = {
    "min_mapping_quality": 30, "min_base_quality": 10, "min_depth": 5, "min_alt_reads": 2, "min_alt_fraction": 0.2, "caller_min_sv_length": 30,
    "min_mosaic_reads": 2, "min_mosaic_mei_reads": 1, "max_mosaic_in_window": 5, "mosaic_window": 1000, "min_sv_length": 50}


def build(resources=Resources(), image="/local/example.sif", **changed):
    return longcalld_call(alignment=ALIGNMENT, reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai"),
                          parameters=CallParameters(**PARAMETERS | changed), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_depth=-1), lambda: build(min_depth=5.0), lambda: build(min_alt_reads=True),
                              lambda: build(min_alt_fraction=20), lambda: build(min_alt_fraction="0.2"), lambda: build(caller_min_sv_length=0),
                              lambda: build(min_sv_length=29), lambda: Reference("/bundle/genome.fa", None),
                              lambda: Resources(cores=0), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai,
            "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai"})
        self.assertEqual(set(task.retained), {"small_vcf", "small_tbi", "sv_vcf", "sv_tbi", "mosaic_vcf", "mosaic_tbi", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        commands = {command(), command(resources=Resources(cores=1))} | {command(**{name: value + 1 if value != 0.2 else 0.3})
                                                                         for name, value in PARAMETERS.items()}
        self.assertEqual(len(commands), len(PARAMETERS) + 2)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))
