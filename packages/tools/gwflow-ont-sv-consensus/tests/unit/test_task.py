import unittest

from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sv_consensus import ConsensusParameters, Reference, Resources, SvCallsets, sv_consensus

CALLERS = "sniffles2", "cutesv", "svpg", "longcalld"
CALLSETS = {caller: Callset("S1.A3", f"/calls/{caller}.vcf.gz", f"/calls/{caller}.vcf.gz.tbi") for caller in CALLERS}
PARAMETERS = {"min_sv_length": 50, "max_distance": 500, "min_sequence_similarity": 0.95, "min_size_similarity": 0.95,
              "max_breakend_distance": 100, "max_genotyped_length": 10000, "min_genotype_mapping_quality": 5}


def build(key="S1.A3", karyotype="/align/karyotype.json", par_regions="/bundle/par.bed", resources=Resources(), image="/local/example.sif", **changed):
    return sv_consensus(callsets=SvCallsets(**CALLSETS), alignment=AlignedSample(key, "/align/alignment.bam", "/align/alignment.bam.bai"),
                        reference=Reference("/bundle/genome.fa", "/bundle/genome.fa.fai", par_regions), karyotype=karyotype,
                        parameters=ConsensusParameters(**PARAMETERS | changed), resources=resources, image=image)


class ConsensusTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(key="S2.A3"), lambda: build(karyotype=None), lambda: build(min_sv_length=0), lambda: build(max_distance=-1),
                              lambda: build(min_sequence_similarity=0), lambda: build(min_size_similarity=95), lambda: build(max_genotyped_length=49),
                              lambda: build(max_breakend_distance="100"), lambda: build(min_genotype_mapping_quality=-1),
                              lambda: SvCallsets(**CALLSETS | {"svpg": Callset("S2.A3", "/calls/svpg.vcf.gz", "/calls/svpg.vcf.gz.tbi")}),
                              lambda: Reference("/bundle/genome.fa", None), lambda: Resources(cores=0), lambda: build(image="relative.sif")):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build(resources={"cores": 1}), lambda: SvCallsets(**CALLSETS | {"svpg": None})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_staged_inputs_and_results(self):
        alignment = {"alignment.bam": "/align/alignment.bam", "alignment.bam.bai": "/align/alignment.bam.bai", "karyotype.json": "/align/karyotype.json"}
        needed = alignment | {f"{caller}.vcf.gz": f"/calls/{caller}.vcf.gz" for caller in CALLERS} | {
            "genome.fa": "/bundle/genome.fa", "genome.fa.fai": "/bundle/genome.fa.fai"}
        self.assertEqual(build().targets["combine"].stage_as, needed | {"par.bed": "/bundle/par.bed"})
        self.assertEqual(build(par_regions=None).targets["combine"].stage_as, needed)
        self.assertEqual(set(build().retained), {"vcf", "tbi", "raw_calls", "versions"})

    def test_every_parameter_and_the_cores_change_the_command(self):
        def command(**options):
            return build(**options).targets["combine"].spec

        changed = {name: value + 1 if isinstance(value, int) else value - 0.1 for name, value in PARAMETERS.items()}
        commands = {command(), command(resources=Resources(cores=1)), *(command(**{name: value}) for name, value in changed.items())}
        self.assertEqual(len(commands), len(PARAMETERS) + 2)
        self.assertEqual(command(), command(resources=Resources(memory="8g", walltime="24:00:00")))
