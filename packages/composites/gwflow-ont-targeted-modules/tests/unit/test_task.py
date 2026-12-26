import tomllib
import unittest
from pathlib import Path

from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_targeted_modules import MODULES, ModuleParameters, ModuleReferences, never_assessed_loci, targeted_modules

TABLE = tomllib.loads((Path(__file__).resolve().parents[2] / "example/profile.toml").read_text())["modules"]
REFERENCES = {"fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai", "mitoscope_fasta": "/bundle/MT.fasta", "mitoscope_kmers_pre": "/bundle/MT.pre",
              "mitoscope_kmers_suf": "/bundle/MT.suf"}
ONE = {"memory": "8g", "walltime": "01:00:00"}
CHILDREN = *MODULES, "unassessed"


def build(changes={}, references=REFERENCES, resources=dict.fromkeys(CHILDREN, ONE), images=dict.fromkeys(CHILDREN, "/local/a.sif"), **options):
    options = {"alignment": AlignedSample("S1.A3", "/tagged/a.bam", "/tagged/a.bam.bai"), "callset": Callset("S1.A3", "/phase/calls.vcf.gz", "/phase/calls.vcf.gz.tbi"),
               "karyotype": "/align/karyotype.json", "cnvs": "/cnv/cnvs.json", "contigs": {"chr1": 1000, "chrM": 16569}} | options
    return targeted_modules(references=ModuleReferences(**references), parameters=ModuleParameters.from_profile(TABLE | changes), resources=resources, images=images, **options)


class ModuleTests(unittest.TestCase):
    def test_validate_before_submission(self):
        everything = dict.fromkeys(CHILDREN, ONE)
        for build_invalid in (
            lambda: build(karyotype=None), lambda: ModuleReferences("genome.fa", None), lambda: build(resources={"unassessed": ONE}),
            lambda: build(resources=everything | {"call": ONE}), lambda: build(images={"baldur": "/local/a.sif"}),
            lambda: build(callset=Callset("S2.A3", "a.vcf.gz", "a.vcf.gz.tbi")),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build({"with_mitoscope": "off"}), lambda: build(alignment="a.bam"), lambda: ModuleParameters.from_profile({})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_every_module_has_a_result_in_every_plan(self):
        """A module must never disappear, because nobody would miss it."""
        wanted = {f"{module}_result" for module in (*MODULES, "never_assessed")}
        for changes in ({}, {f"with_{module}": False for module in MODULES}, *({f"with_{module}": False} for module in MODULES)):
            for references in (REFERENCES, {name: REFERENCES[name] for name in ("fasta", "fai")}):
                with self.subTest(changes=changes, references=[*references]):
                    retained = build(changes, references).retained
                    self.assertEqual({name for name in retained if name.endswith("_result")}, wanted)

    def test_nothing_needs_the_resources_of_a_module_that_does_not_run(self):
        off = {f"with_{module}": False for module in MODULES}
        self.assertEqual(set(build(off, resources={"unassessed": ONE}).retained), {f"{module}_result" for module in (*MODULES, "never_assessed")} | {"unassessed_versions"})

    def test_what_is_never_assessed(self):
        genes = [gene for locus in never_assessed_loci() for gene in locus.genes]
        self.assertLessEqual({"SMN1", "SMN2", "PMS2", "GBA1"}, set(genes))
        self.assertEqual(len(genes), len(set(genes)))
