import unittest

from gwflow_ont_qdnaseq import QdnaseqParameters, Resources, qdnaseq_calls
from gwflow_ont_samples import AlignedSample

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PARAMETERS = {"min_mapping_quality": 37, "min_reads_per_bin": 5, "segment_alpha": 1e-10, "segment_undo_sd": 1.0, "loss_below": 1.5, "gain_above": 2.5}


def build(bins="/bundle/bins.rda", resources=Resources(), image="/local/example.sif", **parameters):
    return qdnaseq_calls(alignment=ALIGNMENT, bins=bins, parameters=QdnaseqParameters(**PARAMETERS | parameters), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(min_mapping_quality=-1), lambda: build(min_mapping_quality=37.0), lambda: build(min_reads_per_bin=0),
                              lambda: build(segment_alpha=0), lambda: build(segment_undo_sd=-1), lambda: build(loss_below=2), lambda: build(gain_above=2),
                              lambda: build(gain_above="2.5"), lambda: build(loss_below=float("nan")), lambda: build(bins=None),
                              lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai, "bins.rda": "/bundle/bins.rda"})
        self.assertEqual(set(task.retained), {"calls", "bins", "versions"})

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        self.assertNotEqual(command(), command(segment_undo_sd=2.0))
        self.assertNotEqual(command(), command(min_mapping_quality=20))
        self.assertEqual(command(), command(resources=Resources(memory="2g", walltime="01:00:00")))
