import ast
import re
import unittest
from importlib.resources import files

from gwflow_ont_inheritance import CheckParameters, CheckResources, ComparisonParameters, Person, Reference, Resources, family_check, inheritance
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import AlignedSample, Callset

CHECK = {"min_genotype_quality": 20, "part_length": 500_000, "min_informative": 20, "min_parts": 1000, "max_shared_errors": 0.15, "fits_up_to": 0.05, "does_not_fit_from": 0.1, "max_equal_share": 0.8,
         "segment_parts": 20, "min_segment_share": 0.1}
COMPARISON = {"max_distance": 500, "min_similarity": 0.7, "min_overlap": 0.5, "min_mapping_quality": 5, "long_run": 7, "votes_each_side": 5, "min_agreement": 0.8, "modules": ["repeats"]}
NAMES = "vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes"


def calls(sample):
    return IntegratedCallset(f"{sample}.A3", **{name: f"/{sample}/{name}" for name in NAMES})


def person(sample):
    return Person(calls(sample), AlignedSample(f"{sample}.A3", f"/{sample}/alignment.bam", f"/{sample}/alignment.bam.bai"))


MOTHER, FATHER = person("S2"), person("S3")


def check(resources=CheckResources(), image="/local/example.sif", people={"mother": calls("S2"), "father": calls("S3")}, **parameters):
    return family_check(family="F1", child=calls("S1"), **people, parameters=CheckParameters(**CHECK | parameters), resources=resources, image=image)


def compare(mother=MOTHER, father=FATHER, parents="/S1/parents.json", outcome="/F1/check.json", joint=Callset("F1.A3", "/F1/joint.vcf.gz", "/F1/joint.vcf.gz.tbi"), child=person("S1"),
            reference=Reference("/genome.fa", "/genome.fa.fai", "/repeats.bed", "/par.bed"), resources=Resources(), image="/local/example.sif", **parameters):
    return inheritance(family="F1", child=child, mother=mother, father=father, parents=parents, check=outcome, joint=joint, reference=reference, parameters=ComparisonParameters(**COMPARISON | parameters),
                       resources=resources, image=image)


def commands(task):
    return tuple(target.spec for target in task.targets.values())


class CheckTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"min_parts": 0}, {"part_length": 1.5}, {"max_shared_errors": 0}, {"max_equal_share": 80}, {"fits_up_to": 0.1}, {"image": "relative.sif"}, {"people": {}}, {"people": {"mother": calls("S1")}},
                        {"people": {"mother": calls("S2"), "father": calls("S2")}}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                check(**options)
        for options in ({"people": {"mother": "/S2/calls.vcf.gz"}}, {"resources": Resources()}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                check(**options)

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        changes = {name: value * 2 if isinstance(value, int) else value * 0.9 for name, value in CHECK.items()}
        self.assertEqual(len({commands(check()), *(commands(check(**{name: value})) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(commands(check()), commands(check(resources=CheckResources(memory="2g"))))
        self.assertEqual({*check().retained}, {"check", "versions"})


class InheritanceTests(unittest.TestCase):
    def test_validate_before_submission(self):
        nobody = {"mother": None, "father": None}
        for options in ({"max_distance": -1}, {"min_similarity": 1.1}, {"min_agreement": 0.5}, {"votes_each_side": 0}, {"modules": "repeats"}, {"image": "relative.sif"}, {"outcome": None}, {**nobody, "outcome": "/F1/check.json"},
                        {"parents": None}, {"father": person("S2")}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                compare(**options)
        for options in ({"mother": calls("S2")}, {"father": "closed"}, {"child": None}, {"joint": "/F1/joint.vcf.gz"}, {"resources": CheckResources()}, {"reference": "/genome.fa"}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                compare(**options)
        with self.assertRaises(ValueError):
            Person(calls("S1"), AlignedSample("S2.A3", "/S2/alignment.bam", "/S2/alignment.bam.bai"))

    def test_only_what_is_compared_is_staged(self):
        staged = compare().targets["compare"].stage_as
        self.assertEqual({name.partition("/")[0] for name in staged if "/" in name}, {"child", "mother", "father"})
        self.assertEqual({*compare().retained}, {"family", "origins", "origins_tbi", "new_variants", "joint_calls", "versions"})
        alone = compare(father=None, joint=None).targets["compare"].stage_as
        self.assertTrue(alone and not any("father" in name or "joint" in name for name in alone))
        nobody = compare(None, None, outcome=None)
        self.assertEqual((nobody.targets["compare"].stage_as, {*nobody.retained}), ({"child/findings.json": "/S1/findings", "parents.json": "/S1/parents.json"}, {"family", "versions"}))

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        changes = {name: value * 2 if isinstance(value, int) else ["parakit"] if name == "modules" else value * 0.9 for name, value in COMPARISON.items()}
        changes |= {"father": None, "resources": Resources(cores=2), "joint": None}
        self.assertEqual(len({commands(compare()), *(commands(compare(**{name: value})) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(commands(compare()), commands(compare(resources=Resources(memory="2g"))))
        # Other users can read the arguments of a job. So the consent of a parent, and why one was not compared, are only in a file.
        self.assertEqual(commands(compare()), commands(compare(parents="/S1/other.json")))
        self.assertIn("/S1/other.json", compare(parents="/S1/other.json").inputs)
        # Linux starts no program with an argument of 128 KiB or more.
        self.assertTrue(all("umask o=" in command and len(command) < 100_000 for command in commands(compare())))


class MessageTests(unittest.TestCase):
    def test_what_the_job_log_can_say_names_nothing(self):
        """Other users can read the job log. So a reason is always the same sentence, without a person, a place, or a number."""
        reasons = [call.args[0] for path in files("gwflow_ont_inheritance").iterdir() if path.name.endswith(".py") for call in ast.walk(ast.parse(path.read_text()))
                   if isinstance(call, ast.Call) and getattr(call.func, "id", None) == "Refused"]
        self.assertGreater(len(reasons), 4)
        for reason in reasons:
            with self.subTest(line=reason.lineno):
                self.assertIsInstance(reason, ast.Constant, "The sentence is put together from other values")
                self.assertIsNone(re.search(r"[0-9{%]|\b(mother|father|child|boy|girl|son|daughter|sample|chr\w*|stopped|closed|consent|fits?|withheld)\b", reason.value, re.IGNORECASE), reason.value)
