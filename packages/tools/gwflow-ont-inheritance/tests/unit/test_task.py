import unittest

from gwflow_ont_inheritance import CheckParameters, CheckResources, ComparisonParameters, NotCompared, Parent, Person, Reference, Resources, family_check, inheritance
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import AlignedSample, Callset

CHECK = {"min_genotype_quality": 20, "part_length": 500_000, "min_informative": 20, "min_parts": 1000, "max_shared_errors": 0.15, "fits_up_to": 0.05, "does_not_fit_from": 0.1, "max_equal_share": 0.8,
         "segment_parts": 20, "min_segment_share": 0.1}
COMPARISON = {"max_distance": 500, "min_similarity": 0.7, "min_overlap": 0.5, "min_mapping_quality": 5, "long_run": 7, "votes_each_side": 5, "min_agreement": 0.8, "modules": ["repeats"]}
NAMES = "vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes"


def calls(sample):
    return IntegratedCallset(f"{sample}.A3", **{name: f"/{sample}/{name}" for name in NAMES})


def person(sample, kind=Person, **options):
    return kind(calls(sample), AlignedSample(f"{sample}.A3", f"/{sample}/alignment.bam", f"/{sample}/alignment.bam.bai"), **options)


MOTHER, FATHER = person("S2", Parent, secondary_findings=True), person("S3", Parent, secondary_findings=False)


def check(resources=CheckResources(), image="/local/example.sif", people={"mother": calls("S2"), "father": calls("S3")}, **parameters):
    return family_check(family="F1", child=calls("S1"), **people, parameters=CheckParameters(**CHECK | parameters), resources=resources, image=image)


def compare(mother=MOTHER, father=FATHER, outcome="/F1/check.json", joint=Callset("F1.A3", "/F1/joint.vcf.gz", "/F1/joint.vcf.gz.tbi"), child=person("S1"),
            reference=Reference("/genome.fa", "/genome.fa.fai", "/repeats.bed", "/par.bed"), resources=Resources(), image="/local/example.sif", **parameters):
    return inheritance(family="F1", child=child, mother=mother, father=father, check=outcome, joint=joint, reference=reference, parameters=ComparisonParameters(**COMPARISON | parameters),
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
        self.assertEqual({*check().retained}, {"check"})


class InheritanceTests(unittest.TestCase):
    def test_validate_before_submission(self):
        nobody = {"mother": NotCompared("closed"), "father": NotCompared("not_listed")}
        for options in ({"max_distance": -1}, {"min_similarity": 1.1}, {"min_agreement": 0.5}, {"votes_each_side": 0}, {"modules": "repeats"}, {"image": "relative.sif"}, {"outcome": None}, {**nobody, "outcome": "/F1/check.json"},
                        {"father": person("S2", Parent, secondary_findings=True)}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                compare(**options)
        for options in ({"mother": person("S2")}, {"father": None}, {"child": calls("S1")}, {"joint": "/F1/joint.vcf.gz"}, {"resources": CheckResources()}, {"reference": "/genome.fa"}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                compare(**options)
        with self.assertRaises(ValueError):
            NotCompared("withheld")
        with self.assertRaises(ValueError):
            Person(calls("S1"), AlignedSample("S2.A3", "/S2/alignment.bam", "/S2/alignment.bam.bai"))

    def test_only_what_is_compared_is_staged(self):
        staged = compare().targets["compare"].stage_as
        self.assertEqual({name.partition("/")[0] for name in staged if "/" in name}, {"child", "mother", "father"})
        self.assertEqual({*compare().retained}, {"family", "origins", "origins_tbi", "new_variants", "joint_calls", "versions"})
        alone = compare(father=NotCompared("stopped"), joint=None).targets["compare"].stage_as
        self.assertTrue(alone and not any("father" in name or "joint" in name for name in alone))
        nobody = compare(NotCompared("closed"), NotCompared("not_listed"), None)
        self.assertEqual((nobody.targets["compare"].stage_as, {*nobody.retained}), ({"child/findings.json": "/S1/findings"}, {"family"}))

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        changes = {name: value * 2 if isinstance(value, int) else ["parakit"] if name == "modules" else value * 0.9 for name, value in COMPARISON.items()}
        changes |= {"father": person("S3", Parent, secondary_findings=True), "resources": Resources(cores=2), "joint": None}
        self.assertEqual(len({commands(compare()), *(commands(compare(**{name: value})) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(commands(compare()), commands(compare(resources=Resources(memory="2g"))))
        # Linux starts no program with an argument of 128 KiB or more.
        self.assertTrue(all("umask o=" in command and len(command) < 100_000 for command in commands(compare())))
