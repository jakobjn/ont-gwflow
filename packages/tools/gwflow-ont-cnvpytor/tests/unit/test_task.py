import unittest

from gwflow_ont_cnvpytor import CnvpytorParameters, Resources, SexChromosomeReference, cnvpytor_calls
from gwflow_ont_samples import AlignedSample

ALIGNMENT = AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai")
REFERENCE = SexChromosomeReference("/bundle/genome.fa", "/bundle/genome.fa.fai", "/bundle/par.bed")
PARAMETERS = {"bin_size": 5000, "min_reads_per_bin": 5, "max_p_value": 0.001, "max_low_mapq_fraction": 0.5, "max_gap_fraction": 0.5}


def build(karyotype="/karyotype/karyotype.json", resources=Resources(), image="/local/example.sif", **parameters):
    return cnvpytor_calls(alignment=ALIGNMENT, karyotype=karyotype, reference=REFERENCE,
                          parameters=CnvpytorParameters(**PARAMETERS | parameters), resources=resources, image=image)


class CallTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(bin_size=150), lambda: build(bin_size=0), lambda: build(bin_size=1000.0), lambda: build(bin_size="1000"),
                              lambda: build(min_reads_per_bin=0), lambda: build(max_p_value=0), lambda: build(max_gap_fraction=1.1),
                              lambda: build(max_low_mapq_fraction=True), lambda: build(max_p_value=float("nan")), lambda: build(karyotype=None),
                              lambda: SexChromosomeReference("genome.fa", "genome.fa.fai", None), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["call"].stage_as, {
            "alignment.bam": ALIGNMENT.bam, "alignment.bam.bai": ALIGNMENT.bai, "karyotype.json": "/karyotype/karyotype.json",
            "genome.fa": REFERENCE.fasta, "genome.fa.fai": REFERENCE.fai, "par.bed": REFERENCE.par_regions})
        self.assertEqual(set(task.retained), {"calls", "table", "versions"})

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["call"].spec

        self.assertNotEqual(command(), command(bin_size=1000))
        self.assertNotEqual(command(), command(max_p_value=0.01))
        self.assertEqual(command(), command(resources=Resources(memory="2g", walltime="01:00:00"), karyotype="/other/karyotype.json"))
