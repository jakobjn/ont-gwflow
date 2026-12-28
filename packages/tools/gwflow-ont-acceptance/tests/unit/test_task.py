import copy
import json
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_acceptance import Criteria, Evidence, Release, Resources, acceptance_evaluation

EXAMPLE = Path(__file__).resolve().parents[2] / "example"


def changed(name, change):
    """A document of the example after a change."""
    document = json.loads((EXAMPLE / name).read_text())
    change(document)
    return document


def load(kind, document):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory, "document.json")
        path.write_text(document if isinstance(document, str) else json.dumps(document))
        return kind.load(path)


def build(criteria=lambda document: None, evidence=lambda document: None, release=lambda document: None, **options):
    return acceptance_evaluation(
        release=load(Release, changed("release.json", release)), criteria=load(Criteria, changed("criteria.json", criteria)),
        evidence=load(Evidence, changed("evidence.json", evidence)), **({"image": "/local/example.sif"} | options))


def command(**options):
    return build(**options).targets["evaluation"].spec


class AcceptanceTests(unittest.TestCase):
    def test_nothing_that_the_laboratory_decides_has_a_default(self):
        """A target that somebody forgot must stop the evaluation, and not become our choice."""
        def fields(node, path=()):
            for name, value in node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else ():
                yield (*path, name)
                yield from fields(value, (*path, name))

        def without(document, path):
            document = copy.deepcopy(document)
            node = document
            for name in path[:-1]:
                node = node[name]
            del node[path[-1]]
            return document

        for kind, name in (Criteria, "criteria.json"), (Evidence, "evidence.json"):
            document = json.loads((EXAMPLE / name).read_text())
            paths = [path for path in fields(document) if isinstance(path[-1], str)]
            self.assertGreater(len(paths), 15)
            for path in paths:
                with self.subTest(document=name, path=path), self.assertRaisesRegex(ValueError, path[-1]):
                    load(kind, without(document, path))

    def test_what_cannot_be_judged_is_refused_before_submission(self):
        def first(document):
            return document["classes"][0]

        for message, options in (
            ("after the first result", {"criteria": lambda document: document.update(fixed_on="2027-02-02")}),
            ("The evidence is from the release", {"release": lambda document: document["source"].update(commit="b" * 40)}),
            ("The evidence is from the release", {"evidence": lambda document: document.update(manifest_sha256="0" * 64)}),
            ("The criteria have no class novel", {"evidence": lambda document: document["confirmed"][0].update({"class": "novel"})}),
            ("more than one entry for repeat_expansion", {"evidence": lambda document: document["confirmed"].append(document["confirmed"][0])}),
            ("names a file twice", {"evidence": lambda document: document["scores"].append(document["scores"][0])}),
            ("more than one class snv", {"criteria": lambda document: document["classes"].append(first(document))}),
            ("above 0 and below 1", {"criteria": lambda document: first(document)["sensitivity"].update(target=1)}),
            ("above 0 and below 1", {"criteria": lambda document: first(document)["precision"].update(target=99)}),
            ("names the callset A1.resolve_pass, but a report is made of A3.resolve_pass", {"criteria": lambda document: first(document)["scores"].update(callset="A1.resolve_pass")}),
            ("names the callset A3.tiers_pass, but", {"criteria": lambda document: first(document)["scores"].update(callset="A3.tiers_pass")}),
            ("snv cannot use INDEL", {"criteria": lambda document: first(document)["scores"].update(type="INDEL")}),
            ("inversion cannot use SNP", {"criteria": lambda document: first(document).update(key="inversion")}),
            ("must name them", {"criteria": lambda document: first(document).update(scores=None)}),
            ("2027-02-30|day is out of range", {"criteria": lambda document: document.update(fixed_on="2027-02-30")}),
            ("is not the manifest of a release", {"release": lambda document: document.pop("reference_bundle")}),
            ("image", {"image": "relative.sif"}),
        ):
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                build(**options)
        for kind in Criteria, Evidence, Release:
            for text in "[", "[]", "null", "[" * 100_000:
                with self.subTest(kind=kind.__name__, text=text[:4]), self.assertRaises(ValueError):
                    load(kind, text)
        with self.assertRaises(TypeError):
            acceptance_evaluation(release=EXAMPLE / "release.json", criteria=None, evidence=None)

    def test_staged_files_and_results(self):
        task = acceptance_evaluation(release=Release.load(EXAMPLE / "release.json"), criteria=Criteria.load(EXAMPLE / "criteria.json"),
                                     evidence=Evidence.load(EXAMPLE / "evidence.json"), image="/local/example.sif")
        self.assertEqual({name: Path(path) for name, path in task.targets["evaluation"].stage_as.items()}, {
            "scores/0.json": EXAMPLE / "scores/HG003.happy.json", "scores/1.json": EXAMPLE / "scores/HG002.truvari.json",
            "campaigns/0.json": EXAMPLE / "campaigns/HG003.json", "campaigns/1.json": EXAMPLE / "campaigns/HG002.json"})
        self.assertEqual(set(task.retained), {"evaluation", "report", "versions"})

    def test_what_changes_the_answer_changes_the_command(self):
        for options in (
            {"criteria": lambda document: document["classes"][0]["sensitivity"].update(target=.995)},
            {"evidence": lambda document: document["confirmed"][0]["known_variants"].update(found=41)},
        ):
            self.assertNotEqual(command(), command(**options))
        # The acceptance does not change what was judged.
        self.assertEqual(command(), command(release=lambda document: document.update(acceptance={"record": "ACC-7"})))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
