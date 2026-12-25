import unittest
from dataclasses import asdict

from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sv_evidence import (
    ConsensusParameters,
    CutesvParameters,
    Sniffles2Parameters,
    SvParameters,
    SvpgParameters,
    SvReferences,
    sv_evidence,
)

CHILDREN = "sniffles2", "cutesv", "svpg", "consensus"
ONE = {"cores": 2, "memory": "8g", "walltime": "01:00:00"}
RESOURCES, IMAGES = dict.fromkeys(CHILDREN, ONE), {child: f"/local/{child}.sif" for child in CHILDREN}
PARAMETERS = SvParameters(
    sniffles2=Sniffles2Parameters("auto", 20, 50),
    cutesv=CutesvParameters(10, 20, 50, 100000, 100, 0.3, 100, 0.3),
    svpg=SvpgParameters(2, 20, 50, 100000),
    consensus=ConsensusParameters(50, 500, 0.95, 0.95, 100, 10000, 5),
)
FILES = {"fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai", "tandem_repeats": "/bundle/repeats.bed", "graph": "/bundle/graph.gfa.gz",
         "par_regions": "/bundle/par.bed"}
LONGCALLD = Callset("S1.A3", "/longcalld/sv.vcf.gz", "/longcalld/sv.vcf.gz.tbi")


def build(longcalld=LONGCALLD, references=SvReferences(**FILES), parameters=PARAMETERS, resources=RESOURCES, images=IMAGES):
    return sv_evidence(alignment=AlignedSample("S1.A3", "/align/alignment.bam", "/align/alignment.bam.bai"), longcalld=longcalld,
                       karyotype="/align/karyotype.json", references=references, parameters=parameters, resources=resources, images=images)


class EvidenceTests(unittest.TestCase):
    def test_validate_before_submission(self):
        without = {child: ONE for child in CHILDREN if child != "svpg"}
        with self.assertRaisesRegex(ValueError, "Provide resources for exactly sniffles2, cutesv, svpg, consensus, not sniffles2, cutesv, consensus"):
            build(resources=without)
        with self.assertRaisesRegex(ValueError, "There are images for longcalld, but the children are sniffles2, cutesv, svpg, consensus"):
            build(images=IMAGES | {"longcalld": "/local/longcalld.sif"})
        for build_invalid in (lambda: build(resources=RESOURCES | {"longcalld": ONE}), lambda: build(longcalld=Callset("S2.A3", "/a", "/b")),
                              lambda: SvReferences(**FILES | {"graph": None}), lambda: SvReferences(**FILES | {"tandem_repeats": None})):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build(references="/bundle"), lambda: build(parameters={}), lambda: build(longcalld="/longcalld/sv.vcf.gz"),
                              lambda: SvParameters(PARAMETERS.cutesv, PARAMETERS.sniffles2, PARAMETERS.svpg, PARAMETERS.consensus),
                              lambda: build(resources=RESOURCES | {"svpg": ONE | {"partition": "gpu"}})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_the_parameters_come_from_one_table_of_a_science_profile(self):
        table = {name: asdict(getattr(PARAMETERS, name)) for name in CHILDREN}
        self.assertEqual(SvParameters.from_profile(table), PARAMETERS)
        for wrong in ({**table, "longcalld": {}}, {name: table[name] for name in CHILDREN if name != "svpg"},
                      {**table, "svpg": table["svpg"] | {"depth": 30}}):
            with self.subTest(names=[*wrong]), self.assertRaises(TypeError):
                SvParameters.from_profile(wrong)

    def test_every_file_of_every_child_is_retained(self):
        raw = {f"{caller}_{name}" for caller in ("sniffles2", "cutesv", "svpg") for name in ("vcf", "tbi", "versions")}
        self.assertEqual(set(build().retained), raw | {"sniffles2_snf", "consensus_vcf", "consensus_tbi", "consensus_raw_calls", "consensus_versions"})
