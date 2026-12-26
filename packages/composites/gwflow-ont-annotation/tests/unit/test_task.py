import tomllib
import unittest
from pathlib import Path

from gwflow_ont_annotation import AnnotationParameters, AnnotationReferences, annotation, not_run
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_ranked_candidates import RankedCandidates

TABLE = tomllib.loads((Path(__file__).resolve().parents[2] / "example/profile.toml").read_text())["annotation"]
CALLSET = IntegratedCallset("S1.A3", **{name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")})
GENOME = {"fasta": "/bundle/genome.fa", "fai": "/bundle/genome.fa.fai"}
SMALL = GENOME | {"genes_gff3": "/bundle/genes.gff3.gz", "clinvar_vcf": "/bundle/clinvar.vcf.gz"}
ONE = {"memory": "8g", "walltime": "01:00:00"}
CHILDREN = "vep", "known_variants", "annotsv", "exomiser", "svanna", "candidate_ranking"
RESOURCES = dict.fromkeys(CHILDREN, ONE)


def build(changes={}, references=SMALL, resources=RESOURCES, images=dict.fromkeys(CHILDREN, "/local/a.sif"), **options):
    options = {"callset": CALLSET, "referral": "/run/referrals/S1.json"} | options
    return annotation(references=AnnotationReferences(**references), parameters=AnnotationParameters.from_profile(TABLE | changes), resources=resources, images=images, **options)


class AnnotationTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (lambda: build(referral=None), lambda: AnnotationReferences("genome.fa", None), lambda: build(resources={"vep": ONE}), lambda: build(resources=RESOURCES | {"ranking": ONE}),
                              lambda: build(images={"ranking": "/local/a.sif"}), lambda: build({"vep": {"distance": -1}})):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for build_invalid in (lambda: build({"with_vep": "off"}), lambda: build(callset="integrated.vcf.gz"), lambda: build(family="family.json"), lambda: AnnotationParameters.from_profile({})):
            with self.subTest(), self.assertRaises(TypeError):
                build_invalid()

    def test_the_ranked_candidates_are_there_in_every_plan(self):
        for changes in ({}, {"with_vep": False}, {"with_vep": False, "with_known_variants": False}):
            for references in (SMALL, GENOME):
                with self.subTest(changes=changes, references=[*references]):
                    outputs = build(changes, references).retained
                    self.assertLessEqual({"candidates", "ranking", "variants", "variants_tbi"}, outputs.keys())
                    RankedCandidates("S1.A3", **{name: outputs[name] for name in ("candidates", "ranking", "variants", "variants_tbi")})
        self.assertLessEqual({"vep_summary", "vep_lines", "known_variants_versions", "candidate_ranking_versions"}, build().retained.keys())

    def test_what_the_parents_say_is_an_input_only_for_the_child_of_a_family(self):
        files = {name: f"/results/{name}" for name in ("family", "origins", "origins_tbi", "new_variants", "joint_calls")}
        alone, none_compared, compared = ({*build(family=family).inputs} for family in (None, FamilyResult("S1.A3", files["family"]), FamilyResult("S1.A3", **files)))
        self.assertEqual((none_compared - alone, compared - alone), ({"/results/family"}, {"/results/family", "/results/origins"}))

    def test_nothing_needs_the_resources_of_a_tool_that_does_not_run(self):
        build(references=GENOME, resources={"candidate_ranking": ONE})

    def test_one_collection_is_enough_to_compare(self):
        parameters = AnnotationParameters.from_profile(TABLE)
        self.assertNotIn("known_variants", not_run(AnnotationReferences(**SMALL), parameters))
        self.assertIn("clinvar_vcf", not_run(AnnotationReferences(**GENOME), parameters)["known_variants"])
        self.assertEqual(not_run(AnnotationReferences(**GENOME), parameters)["vep"], "The reference bundle has no genes_gff3.")

    def test_the_result_names_every_database_with_its_terms(self):
        source = {"version": "2026-12-21", "clinical_use": "unclear", "note": "Nobody has asked.", "license": "Not stated"}
        databases = {(database.name, database.used_by): database for database in AnnotationReferences(**SMALL, sources={"clinvar_vcf": source}).databases}
        found = databases["clinvar_vcf", "known_variants"]
        self.assertEqual((found.version, found.clinical_use, found.note), ("2026-12-21", "unclear", "Nobody has asked."))
        self.assertIsNone(databases["gnomad_sv_vcf", "known_variants"].version)
        self.assertLessEqual({("gene_names", "svanna"), ("gene_names", "candidate_ranking")}, databases.keys())


if __name__ == "__main__":
    unittest.main()
