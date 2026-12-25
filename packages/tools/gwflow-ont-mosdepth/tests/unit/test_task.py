import unittest

from gwflow_ont_mosdepth import DepthParameters, Resources, mosdepth_bins, mosdepth_windows
from gwflow_ont_samples import AlignedSample

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")


def build(quality=20, windows="/bundle/depth windows.bed", **options):
    return mosdepth_windows(alignment=ALIGNMENT, windows=windows, parameters=DepthParameters(quality),
                            **({"image": "/local/example.sif"} | options))


class DepthTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(-1), lambda: build(255), lambda: build("20"), lambda: build(True), lambda: build(windows=None),
                              lambda: Resources(cores=0), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["depth"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai, "windows.bed": "/bundle/depth windows.bed"})
        self.assertEqual(set(task.retained), {"windows", "metrics", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        def command(*args, **options):
            return build(*args, **options).targets["depth"].spec

        self.assertNotEqual(command(), command(10))
        self.assertNotEqual(command(), command(resources=Resources(cores=1)))
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="12:00:00")))

    def test_equal_bins(self):
        def bins(size):
            return mosdepth_bins(alignment=ALIGNMENT, bin_size=size, parameters=DepthParameters(20), image="/local/example.sif")

        task = bins(1000)
        self.assertEqual(task.targets["depth"].stage_as, {"alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai})
        self.assertEqual(set(task.retained), {"bins", "summary", "versions"})
        self.assertNotEqual(task.targets["depth"].spec, bins(500).targets["depth"].spec)
        for size in (0, 1000.0, "1000", True):
            with self.subTest(size=size), self.assertRaises(ValueError):
                bins(size)
