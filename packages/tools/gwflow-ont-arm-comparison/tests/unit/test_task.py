import copy
import json
import unittest
from pathlib import Path

from gwflow_ont_arm_comparison import ArmScores, BootstrapParameters, CpuHours, Criteria, Resources, arm_comparison

DOCUMENT = json.loads((Path(__file__).resolve().parents[2] / "example/criteria.json").read_text())
HOURS = {"genome": "HG002", "arm": "A1", "steps": "alignment", "jobs": 1, "reserved": 2, "used": 1, "lost_jobs": 0, "lost": 0}


def scored(genome="HG002", arm="A1", scorer="happy"):
    return ArmScores(genome, arm, "resolve_pass", scorer, f"/{genome}/{arm}/{scorer}.json", f"/{genome}/{arm}/{scorer}.gz")


ALL = [scored("HG002", arm, scorer) for arm in ("A1", "A3") for scorer in ("happy", "truvari")]


def criteria(change=lambda document: None):
    document = copy.deepcopy(DOCUMENT)
    change(document)
    return Criteria(document)


def build(scores=ALL, **options):
    return arm_comparison(**({"scores": scores, "fai": "/genome.fa.fai", "production_arm": "A3", "criteria": criteria(), "parameters": BootstrapParameters(),
                              "image": "/local/example.sif"} | options))


class ComparisonTests(unittest.TestCase):
    def test_validate_before_submission(self):
        margins = DOCUMENT["scores"][0]["margins"]
        for text, build_invalid in (
            ("HG003 is kept back as the test genome", lambda: scored("HG003")),
            ("ArmScores needs places", lambda: ArmScores("HG002", "A1", "resolve_pass", "happy", "a", None)),
            ("above 0 and below 1", lambda: criteria(lambda document: document["scores"][0]["margins"][0].update(recall=0))),
            ("two margins for resolve_pass/happy/all/SNP/all", lambda: criteria(lambda document: document["scores"][0]["margins"].append(margins[0]))),
            ("the same stage and scorer twice", lambda: criteria(lambda document: document["scores"].append(document["scores"][0]))),
            ("nothing would decide", lambda: criteria(lambda document: [score.update(margins=None) for score in document["scores"]])),
            ("min_windows", lambda: BootstrapParameters(min_windows=1)), ("replicates", lambda: BootstrapParameters(replicates=10)),
            ("twice", lambda: CpuHours([HOURS, HOURS], [])),
            ("another arm, not only A3", lambda: build([item for item in ALL if item.arm == "A3"])),
            ("the arm of production", lambda: build([item for item in ALL if item.arm == "A1"])),
            ("HG002 has no resolve_pass/truvari in A3, but another arm has it", lambda: build(ALL[:3])),
            ("HG001 has A1, but not A3", lambda: build([*ALL, scored("HG001")])),
            ("No genome has resolve_pass/truvari", lambda: build([item for item in ALL if item.scorer == "happy"])),
            # Without this, the rule would be applied to A2 without the large variants.
            ("A2 has resolve_pass/truvari in no genome", lambda: build([*ALL, scored("HG001", "A2"), scored("HG001", "A3")])),
            ("once", lambda: build([*ALL, ALL[0]])), ("absolute path", lambda: build(image="relative.sif")), ("index of the reference", lambda: build(fai=None)),
        ):
            with self.subTest(text), self.assertRaisesRegex(ValueError, text):
                build_invalid()
        for wrong_type in (lambda: build([]), lambda: build(criteria=DOCUMENT), lambda: build(cpu_hours={})):
            with self.subTest(), self.assertRaises(TypeError):
                wrong_type()

    def test_staged_files_and_results(self):
        task = build([*reversed(ALL), scored("HG002", "A1", "vcfdist")])
        self.assertEqual(task.targets["comparison"].stage_as, {
            "genome.fa.fai": "/genome.fa.fai", "0/scores.json": "/HG002/A1/happy.json", "0/places": "/HG002/A1/happy.gz",
            "1/scores.json": "/HG002/A1/truvari.json", "1/places": "/HG002/A1/truvari.gz", "2/scores.json": "/HG002/A3/happy.json", "2/places": "/HG002/A3/happy.gz",
            "3/scores.json": "/HG002/A3/truvari.json", "3/places": "/HG002/A3/truvari.gz"}, "The criteria do not name vcfdist")
        self.assertEqual(set(task.retained), {"comparison", "report", "versions"})

    def test_what_changes_the_result_changes_the_command(self):
        command = build().targets["comparison"].spec
        for changed in (build(criteria=criteria(lambda document: document.update(seed=28))), build(parameters=BootstrapParameters(block_length=1_000_000)),
                        build(cpu_hours=CpuHours([HOURS], [])), build([scored("HG001", item.arm, item.scorer) for item in ALL])):
            self.assertNotEqual(command, changed.targets["comparison"].spec)
        self.assertEqual(command, build([*reversed(ALL)], resources=Resources(memory="9g")).targets["comparison"].spec)
