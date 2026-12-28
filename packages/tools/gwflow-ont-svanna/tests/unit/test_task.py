import unittest

from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_svanna import Database, Ontology, Resources, SimilarityResources, SvannaParameters, svanna, term_similarity

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}
ONTOLOGY = {name: f"/reference/{name}" for name in ("terms", "diseases", "disease_genes", "gene_names")}


def build(referral="/run/referrals/S1.json", archive="/reference/svanna.zip", resources=Resources(), image="/local/example.sif", **values):
    parameters = SvannaParameters(**{"frequent_share": 0.01, "min_overlap": 0.8} | values)
    return svanna(callset=IntegratedCallset("S1.A3", **FILES), referral=referral, database=Database(archive, Ontology(**ONTOLOGY), "/reference/table.csv.gz"), parameters=parameters, resources=resources, image=image)


class SvannaTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"archive": None}, {"referral": None}, {"frequent_share": 0}, {"min_overlap": 80}, {"min_overlap": True}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for wrong in ({"memory": "32"}, {"memory": "1.5g"}, {"cores": 0}):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                Resources(**wrong)
        with self.assertRaises(ValueError):
            Ontology(**ONTOLOGY | {"diseases": None})

    def test_java_gets_less_memory_than_the_job(self):
        self.assertIn("-Xmx24576m", build(resources=Resources(memory="32g")).targets["judge"].spec)
        self.assertIn("-Xmx750m", build(resources=Resources(memory="1000m")).targets["judge"].spec)
        table = term_similarity(ontology=Ontology(**ONTOLOGY), resources=SimilarityResources(memory="4g"), image="/local/example.sif")
        self.assertIn("-Xmx3072m", table.targets["table"].spec)
        self.assertIn("--version", table.targets["table"].spec)
        self.assertEqual({*table.retained}, {"table", "versions"})

    def test_the_command_is_closed_to_others_and_names_no_symptom(self):
        command = build().targets["judge"].spec
        self.assertIn("umask o=", command)
        self.assertNotIn("--phenotype-term", command)

    def test_parameters_change_the_command(self):
        commands = {build(**options).targets["judge"].spec for options in ({}, {"frequent_share": 0.02}, {"min_overlap": 0.5})}
        self.assertEqual(len(commands), 3)
        self.assertEqual({*build().retained}, {"summary", "lines", "versions"})


if __name__ == "__main__":
    unittest.main()
