import unittest

from gwflow_ont_longphase import Annotation, HaplotagResources, PhaseParameters, PhaseResources, Reference, longphase_haplotag, longphase_phase
from gwflow_ont_samples import AlignedSample, Callset

VALUES = {"tiers": ["PASS"], "max_sv_length": 10000, "use_methylation": True}
OF_THE_SAMPLE = {"callset": Callset("S1.A3", "/backbone/calls.vcf.gz", "/backbone/calls.vcf.gz.tbi"), "alignment": AlignedSample("S1.A3", "/align/a.bam", "/align/a.bam.bai"),
                 "reference": Reference("/bundle/genome.fa", "/bundle/genome.fa.fai"), "image": "/local/example.sif"}
OF_ANOTHER = AlignedSample("S2.A3", "/align/a.bam", "/align/a.bam.bai")
OPTIONS = {"annotation", "karyotype", "resources"} | OF_THE_SAMPLE.keys()


def phase(**changed):
    values = {name: value for name, value in changed.items() if name not in OPTIONS}
    given = {"karyotype": "/align/karyotype.json", "annotation": Annotation("/bundle/genes.gff3.gz", "/bundle/par.bed")} | {name: changed[name] for name in changed.keys() & OPTIONS}
    return longphase_phase(parameters=PhaseParameters(**VALUES | values), **OF_THE_SAMPLE | given)


def haplotag(**changed):
    return longphase_haplotag(**OF_THE_SAMPLE | changed)


def commands(task):
    return tuple(target.spec for target in task.targets.values())


class LongPhaseTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
                lambda: phase(tiers=[]), lambda: phase(tiers="PASS"), lambda: phase(max_sv_length=-1), lambda: phase(max_sv_length=1.5), lambda: phase(use_methylation="yes"),
                lambda: phase(karyotype=None), lambda: phase(image="relative.sif"), lambda: phase(alignment=OF_ANOTHER), lambda: haplotag(alignment=OF_ANOTHER),
                lambda: haplotag(image="relative.sif"), lambda: Reference("/bundle/genome.fa", None), lambda: Annotation(None),
                lambda: PhaseResources(methylation_cores=0), lambda: PhaseResources(cores=True), lambda: HaplotagResources(cores="4")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: phase(callset="/backbone/calls.vcf.gz"), lambda: phase(alignment="/a.bam"), lambda: phase(resources=HaplotagResources()),
                              lambda: phase(annotation="/bundle/genes.gff3.gz"), lambda: haplotag(resources=PhaseResources()), lambda: haplotag(reference="/bundle/genome.fa")):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_retained_results(self):
        self.assertEqual(set(phase().retained), {"vcf", "tbi", "blocks", "genes", "metrics", "versions"})
        self.assertEqual(set(haplotag().retained), {"bam", "bai", "metrics", "versions"})

    def test_without_methylation_nothing_looks_for_it(self):
        self.assertEqual(set(phase().targets), {"methylation", "phase"})
        self.assertEqual(set(phase(use_methylation=False).targets), {"phase"})

    def test_every_parameter_changes_a_command_and_memory_does_not(self):
        changes = {"tiers": ["PASS", "check"], "max_sv_length": 500, "use_methylation": False}
        self.assertEqual(len({commands(phase()), *(commands(phase(**{name: value})) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(commands(phase()), commands(phase(resources=PhaseResources(memory="1g", methylation_memory="1g"))))
        self.assertEqual(commands(haplotag()), commands(haplotag(resources=HaplotagResources(memory="1g"))))
