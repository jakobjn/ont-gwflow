import unittest

from gwflow_ont_error_overlap import ErrorTable, Resources, SharingParameters, error_overlap


def table(caller, error_mode="read_signatures"):
    return ErrorTable(f"HG002.A3.{caller}", error_mode, f"/scores/{caller}/events.tsv.gz", f"/scores/{caller}/scores.json")


def build(tables=(table("sniffles2"), table("svpg")), parameters=SharingParameters(500), **options):
    return error_overlap(tables=tables, parameters=parameters, **({"image": "/local/example.sif"} | options))


class OverlapTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for build_invalid in (
            lambda: ErrorTable("", "pileup", "a", "b"), lambda: ErrorTable("a", "", "a", "b"), lambda: ErrorTable("a", "pileup", None, "b"),
            lambda: SharingParameters(-1), lambda: SharingParameters(True), lambda: SharingParameters(500, min_similarity=0),
            lambda: build(tables=[table("svpg")]), lambda: build(tables=[table("svpg"), table("svpg", "pileup")]), lambda: build(image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()
        for wrong_type in (SharingParameters, lambda: build(parameters=500), lambda: build(tables=["a", "b"])):
            with self.subTest(), self.assertRaises(TypeError):
                wrong_type()

    def test_staged_files_and_results(self):
        task = build()
        self.assertEqual(task.targets["overlap"].stage_as, {
            "0/events.tsv.gz": "/scores/sniffles2/events.tsv.gz", "0/scores.json": "/scores/sniffles2/scores.json",
            "1/events.tsv.gz": "/scores/svpg/events.tsv.gz", "1/scores.json": "/scores/svpg/scores.json"})
        self.assertEqual(set(task.retained), {"overlap", "table", "versions"})

    def test_what_changes_the_result_changes_the_command(self):
        command = build().targets["overlap"].spec
        for changed in (build(parameters=SharingParameters(501)), build(parameters=SharingParameters(500, min_similarity=.8)),
                        build(tables=[table("sniffles2"), table("svpg", "another")])):
            self.assertNotEqual(command, changed.targets["overlap"].spec)
        self.assertEqual(command, build(resources=Resources(memory="8g")).targets["overlap"].spec)
