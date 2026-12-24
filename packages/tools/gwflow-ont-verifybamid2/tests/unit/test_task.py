import unittest

from gwflow_ont_samples import AlignedSample
from gwflow_ont_verifybamid2 import ContaminationPanel, Resources, verifybamid2_contamination

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
PANEL = {"ud": "/bundle/a.UD", "mu": "/bundle/b.mu", "bed": "/bundle/c.bed", "fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai"}


def build(**options):
    return verifybamid2_contamination(alignment=ALIGNMENT, panel=ContaminationPanel(**PANEL), **({"image": "/local/example.sif"} | options))


class ContaminationTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: ContaminationPanel(**PANEL | {"mu": None}), lambda: Resources(cores=0),
                              lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"cores": 1})

    def test_the_panel_files_get_the_names_that_the_tool_expects(self):
        task = build()
        self.assertEqual(task.targets["contamination"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai, "genome.fa": PANEL["fasta"], "genome.fa.fai": PANEL["fai"],
            "panel.UD": PANEL["ud"], "panel.mu": PANEL["mu"], "panel.bed": PANEL["bed"]})
        self.assertEqual(set(task.retained), {"metrics", "versions"})

    def test_the_report_to_the_authors_is_blocked_before_the_tool_runs(self):
        before, *_ = build().targets["contamination"].spec.split("verifybamid2 --SVDPrefix")
        self.assertIn("export http_proxy=http://127.0.0.1:9\n", before)

    def test_only_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["contamination"].spec

        self.assertNotEqual(command(), command(resources=Resources(cores=1)))
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="12:00:00")))
