import unittest

from gwflow_ont_annotation_result import AnnotationFiles
from gwflow_ont_candidate_ranking import TOOLS, Annotations, Database, GeneKnowledge, RankingParameters, Resources, candidate_ranking
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_ranked_candidates import RULES

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}
POINTS = {rule: 0 for rule in RULES if rule not in ("consequence", "module_finding")}
PARAMETERS = {"points": POINTS, "consequences": {"stop_gained": 5}, "findings": {"other": 1}, "frequent_share": 0.01, "common_share": 0.05, "min_number": 200, "top_places": 10}


def build(tools={}, referral="/run/referral.json", knowledge=GeneKnowledge(), databases=(), resources=Resources(), image="/local/example.sif", family=None, **parameters):
    given = {name: f"{name} is switched off." for name in TOOLS} | tools
    return candidate_ranking(annotations=Annotations(IntegratedCallset("S1.A3", **FILES), given), referral=referral, knowledge=knowledge, databases=databases, resources=resources, image=image, family=family,
                             parameters=RankingParameters(**PARAMETERS | parameters))


class RankingTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"points": POINTS | {"new_rule": 1}}, {"points": {"check": -1}}, {"points": POINTS | {"check": 1}}, {"points": POINTS | {"panel_gene": -1}}, {"points": POINTS | {"check": 0.5}},
                        {"consequences": {}}, {"findings": {}}, {"frequent_share": 0.05}, {"common_share": 1}, {"min_number": 0}, {"top_places": True}, {"referral": None}, {"image": "relative.sif"},
                        {"tools": {"another": "No."}}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for options in ({"tools": {"vep": None}}, {"tools": {"vep": 5}}, {"databases": ["vep"]}, {"knowledge": {}}, {"resources": {"memory": "1g"}}, {"family": "/results/family.json"}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                build(**options)

    def test_the_parents_are_an_input_only_if_they_were_compared(self):
        files = {name: f"/results/{name}" for name in ("family", "origins", "origins_tbi", "new_variants", "joint_calls")}
        alone, none_compared, compared = ({*build(family=family).inputs} for family in (None, FamilyResult("S1.A3", files["family"]), FamilyResult("S1.A3", **files)))
        self.assertEqual((none_compared - alone, compared - alone), ({"/results/family"}, {"/results/family", "/results/origins"}))

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        def command(**options):
            target, = build(**options).targets.values()
            return target.spec

        changes = {"points": POINTS | {"check": -1}, "consequences": {"stop_gained": 4}, "findings": {"other": 2}, "frequent_share": 0.02, "common_share": 0.1, "min_number": 100, "top_places": 5,
                   "tools": {"vep": AnnotationFiles("/vep.json", "/vep.jsonl.gz")}, "databases": [Database("hpo_genes", "candidate_ranking", "2026-12-09")], "knowledge": GeneKnowledge(hpo_genes="/genes.txt"),
                   "family": FamilyResult("S1.A3", "/results/family.json")}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="4g")))
        self.assertIn("umask o=", command())
        self.assertEqual({*build().retained}, {"candidates", "ranking", "variants", "variants_tbi", "versions"})


if __name__ == "__main__":
    unittest.main()
