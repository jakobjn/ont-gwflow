import json
import unittest

from gwflow_ont_exomiser import Data, ExomiserParameters, Resources, exomiser
from gwflow_ont_integrated_callset import IntegratedCallset

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}
PARAMETERS = {"dominant_share": 0.001, "homozygous_share": 0.001, "compound_share": 0.02, "mitochondrial_share": 0.002, "min_gene_score": 0.501, "predictors": ["MVP"]}


def build(referral="/run/referrals/S1.json", genome="/reference/2512_hg38.zip", resources=Resources(), image="/local/example.sif", **values):
    return exomiser(callset=IntegratedCallset("S1.A3", **FILES), referral=referral, data=Data(genome, "/reference/2512_phenotype.zip"), parameters=ExomiserParameters(**PARAMETERS | values), resources=resources, image=image)


class ExomiserTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"genome": None}, {"referral": None}, {"compound_share": 2.0}, {"min_gene_score": None}, {"predictors": []}, {"predictors": "MVP"}, {"predictors": ["REMM"]}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for wrong in ({"memory": "32"}, {"cores": 0}):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                Resources(**wrong)

    def test_java_gets_less_memory_than_the_job(self):
        self.assertIn("-Xmx24576m", build(resources=Resources(memory="32g")).targets["judge"].spec)
        self.assertIn("-Xmx750m", build(resources=Resources(memory="1000m")).targets["judge"].spec)

    def test_the_command_is_closed_to_others(self):
        self.assertIn("umask o=", build().targets["judge"].spec)

    def test_each_parameter_changes_the_command(self):
        first = build().targets["judge"].spec
        self.assertIn(json.dumps(["MVP"]), first)
        for name in PARAMETERS:
            changed = ["REVEL"] if name == "predictors" else 0.5
            self.assertNotEqual(first, build(**{name: changed}).targets["judge"].spec, name)
        self.assertEqual({*build().retained}, {"summary", "lines", "versions"})


if __name__ == "__main__":
    unittest.main()
