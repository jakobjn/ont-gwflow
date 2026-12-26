import unittest

from gwflow_ont_annotsv import Annotations, AnnotsvParameters, Resources, annotsv
from gwflow_ont_integrated_callset import IntegratedCallset

FILES = {name: f"/results/{name}" for name in ("vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")}


def build(archive="/reference/annotations.tar.gz", resources=Resources(), image="/local/example.sif", **values):
    parameters = AnnotsvParameters(**{"genes": "RefSeq", "benign_share": 0.01} | values)
    return annotsv(callset=IntegratedCallset("S1.A3", **FILES), annotations=Annotations(archive), parameters=parameters, resources=resources, image=image)


class AnnotsvTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"archive": None}, {"genes": "UCSC"}, {"benign_share": 0.0001}, {"benign_share": 0.2}, {"benign_share": True}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_the_command_is_closed_to_others_and_has_no_option_for_symptoms(self):
        command = build().targets["judge"].spec
        self.assertIn("umask o=", command)
        # With -hpo, AnnotSV starts a web service, and other users can read the symptoms in its arguments.
        self.assertNotIn("-hpo", command.partition("AnnotSV -annotationsDir")[2].partition("annotsv.log")[0])

    def test_parameters_change_the_command_and_memory_does_not(self):
        def command(**options):
            return build(**options).targets["judge"].spec

        self.assertEqual(len({command(), command(genes="ENSEMBL"), command(benign_share=0.02)}), 3)
        self.assertEqual(command(), command(resources=Resources(memory="32g")))
        self.assertEqual({*build().retained}, {"summary", "lines", "versions"})


if __name__ == "__main__":
    unittest.main()
