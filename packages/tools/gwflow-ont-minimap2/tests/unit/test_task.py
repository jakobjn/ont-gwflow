import unittest

from gwflow_ont_minimap2 import IndexParameters, ReferenceFasta, Resources, minimap2_index


def build(preset="lr:hq", resources=Resources(), **options):
    return minimap2_index(reference=ReferenceFasta("a genome.fa"), parameters=IndexParameters(preset),
                          resources=resources, **({"image": "/local/example.sif"} | options))


class IndexTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: build("lr:hq -k 5"), lambda: build(""), lambda: build(image="relative.sif"),
            lambda: ReferenceFasta(""), lambda: ReferenceFasta("genome.fa.gz"),
            lambda: Resources(cores=0), lambda: Resources(cores="3"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_staged_input_and_results(self):
        task = build()
        for target in task.targets.values():
            self.assertEqual(str(target.image), "/local/example.sif")
            self.assertEqual(target.stage_as, {"genome.fa": "a genome.fa"})
        self.assertEqual(set(task.retained), {"minimap2_index", "fai", "dict", "versions"})

    def test_analysis_and_cores_change_the_command(self):
        def commands(*args, **options):
            return [target.spec for target in build(*args, **options).targets.values()]

        self.assertNotEqual(commands(), commands("map-ont"))
        self.assertNotEqual(commands(), commands(resources=Resources(cores=1)))
        self.assertEqual(commands(), commands(resources=Resources(memory="20g", walltime="02:00:00")))
