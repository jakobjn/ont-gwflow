import unittest

from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_vep import Genome, Resources, VepParameters, vep

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}


def build(distance=0, genes_gff3="/reference/genes.gff3.gz", resources=Resources(), image="/local/example.sif"):
    return vep(callset=IntegratedCallset("S1.A3", **FILES), genome=Genome("/reference/genome.fa", "/reference/genome.fa.fai", genes_gff3), parameters=VepParameters(distance), resources=resources, image=image)


class VepTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"distance": -1}, {"distance": True}, {"distance": 0.5}, {"genes_gff3": None}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        with self.assertRaises(ValueError):
            Resources(cores=0)
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_every_job_is_closed_to_others_and_vep_never_asks_for_a_database(self):
        commands = {name: target.spec for name, target in build().targets.items()}
        self.assertEqual([name for name, command in commands.items() if "umask o=" not in command], [])
        for option in ("--database", "--cache", "--registry", "--plugin", "--host"):
            self.assertNotIn(option, commands["annotate"])

    def test_the_distance_and_the_processes_change_the_command_and_memory_does_not(self):
        def command(**options):
            return build(**options).targets["annotate"].spec

        self.assertEqual(len({command(), command(distance=100), command(resources=Resources(cores=2))}), 3)
        self.assertEqual(command(), command(resources=Resources(memory="16g")))
        self.assertEqual({*build().retained}, {"summary", "lines", "versions"})


if __name__ == "__main__":
    unittest.main()
