import tempfile
import tomllib
import unittest
from pathlib import Path

from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_targeted_modules import MODULES, ModuleParameters, ModuleReferences, never_assessed_loci, targeted_modules

TABLE = tomllib.loads((Path(__file__).resolve().parents[2] / "example/profile.toml").read_text())["modules"]
REFERENCES = {"fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai", "mitoscope_fasta": "/bundle/MT.fasta", "mitoscope_kmers_pre": "/bundle/MT.pre",
              "mitoscope_kmers_suf": "/bundle/MT.suf"}
PANEL = {"locityper_kmers": "/bundle/counts.jf", "locityper_db": "/bundle/panel.tar"}
GRAPH = {"parakit_graph": "/bundle/graph.gfa", "parakit_nodes": "/bundle/nodes.tsv", "parakit_config": "/bundle/config.json", "parakit_clinvar": "/bundle/clinvar.tsv"}
ONE = {"memory": "8g", "walltime": "01:00:00"}
CHILDREN = *MODULES, "unassessed"
RESOURCES = dict.fromkeys(CHILDREN, ONE) | {"locityper": ONE | {"cores": 8}}


def build(changes={}, references=REFERENCES, resources=RESOURCES, images=dict.fromkeys(CHILDREN, "/local/a.sif"), **options):
    options = {"alignment": AlignedSample("S1.A3", "/tagged/a.bam", "/tagged/a.bam.bai"), "callset": Callset("S1.A3", "/phase/calls.vcf.gz", "/phase/calls.vcf.gz.tbi"),
               "karyotype": "/align/karyotype.json", "cnvs": "/cnv/cnvs.json", "contigs": {"chr1": 1000, "chrM": 16569}} | options
    return targeted_modules(references=ModuleReferences(**references), parameters=ModuleParameters.from_profile(TABLE | changes), resources=resources, images=images, **options)


class ModuleTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.bed = Path(directory.name, "loci.bed")
        self.bed.write_text("chr6\t29941259\t29949572\tHLA-A\n")

    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: build(karyotype=None), lambda: ModuleReferences("genome.fa", None), lambda: build(resources={"unassessed": ONE}),
            lambda: build(resources=RESOURCES | {"call": ONE}), lambda: build(images={"baldur": "/local/a.sif"}),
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
        everything = REFERENCES | PANEL | GRAPH | {"locityper_loci": self.bed}
        for changes in ({}, {f"with_{module}": False for module in MODULES}, *({f"with_{module}": False} for module in MODULES)):
            for references in (everything, everything | {"locityper_db": None}, REFERENCES, {name: REFERENCES[name] for name in ("fasta", "fai")}):
                with self.subTest(changes=changes, references=[*references]):
                    retained = build(changes, references).retained
                    self.assertEqual({name for name in retained if name.endswith("_result")}, wanted)

    def test_nothing_needs_the_resources_of_a_module_that_does_not_run(self):
        off = {f"with_{module}": False for module in MODULES}
        self.assertEqual(set(build(off, resources={"unassessed": ONE}).retained), {f"{module}_result" for module in (*MODULES, "never_assessed")} | {"unassessed_versions"})

    def test_a_panel_cannot_judge_what_is_never_assessed(self):
        """A tool can offer an answer for these genes. Nobody has validated one."""
        for bed, reason in (("chr5\t70900000\t70960000\tSMN\n", "the locus SMN, but SMN1 and SMN2"), ("chr7\t6800000\t6810000\tPSEUDO\n", "the locus PSEUDO, but PMS2")):
            self.bed.write_text("chr6\t29941259\t29949572\tHLA-A\n" + bed)
            for changes in ({}, {"with_locityper": False}):
                with self.subTest(bed=bed, changes=changes), self.assertRaisesRegex(ValueError, reason):
                    build(changes, REFERENCES | PANEL | {"locityper_loci": self.bed})

    def test_what_is_never_assessed(self):
        genes = [gene for locus in never_assessed_loci() for gene in locus.genes]
        self.assertLessEqual({"SMN1", "SMN2", "PMS2", "GBA1"}, set(genes))
        self.assertEqual(len(genes), len(set(genes)))
