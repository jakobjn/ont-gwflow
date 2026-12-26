import unittest

from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_known_variants import DATABASES, Collections, MatchParameters, Resources, known_variants

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}
VALUES = {"max_distance": 100, "min_size_ratio": 0.7, "min_overlap": 0.8}


def build(databases=("clinvar_vcf",), resources=Resources(), image="/local/example.sif", **values):
    return known_variants(callset=IntegratedCallset("S1.A3", **FILES), collections=Collections(**{name: f"/reference/{name}" for name in databases}), parameters=MatchParameters(**VALUES | values),
                          resources=resources, image=image)


class KnownVariantsTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"max_distance": -1}, {"max_distance": 1.5}, {"min_size_ratio": 0}, {"min_size_ratio": True}, {"min_overlap": 1.1}, {"databases": ()}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_the_databases_and_every_parameter_change_the_command_and_memory_does_not(self):
        def command(**options):
            target, = build(**options).targets.values()
            return target.spec

        changes = {"max_distance": 50, "min_size_ratio": 0.5, "min_overlap": 0.5, "databases": DATABASES}
        self.assertEqual(len({command(), *(command(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(command(), command(resources=Resources(memory="4g")))
        self.assertIn("umask o=", command())
        self.assertEqual({*build().retained}, {"summary", "lines", "versions"})


if __name__ == "__main__":
    unittest.main()
