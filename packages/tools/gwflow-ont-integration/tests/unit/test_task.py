import unittest

from gwflow_ont_integration import Evidence, IntegrationParameters, Reference, Resources, integration
from gwflow_ont_samples import Callset

FILES = {name: f"/results/{name}" for name in ("gvcf", "cnvs", "karyotype", "phase_blocks", "phase_genes")}
RULE = {"name": "not_validated", "reason": "Nothing is validated yet."}


def callset(name, key="S1.A3"):
    return Callset(key, f"/results/{name}.vcf.gz", f"/results/{name}.vcf.gz.tbi")


def build(evidence={}, reference=Reference("/bundle/genes.gff3.gz", "/bundle/par.bed"), resources=Resources(), image="/local/example.sif", **parameters):
    given = FILES | {"phased": callset("phased"), "mosaic": callset("mosaic"), "modules": {"repeats": "/modules/repeats.json"}} | evidence
    return integration(evidence=Evidence(**given), reference=reference, resources=resources, image=image,
                       parameters=IntegrationParameters(**{"min_genotype_quality": 20, "confirm": [RULE]} | parameters))


class IntegrationTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"evidence": {"mosaic": callset("mosaic", "S2.A3")}}, *({"evidence": {name: None}} for name in FILES), {"evidence": {"modules": {}}}, {"evidence": {"modules": {"repeats": None}}},
                        {"min_genotype_quality": 0}, {"min_genotype_quality": True}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        for options in ({"evidence": {"phased": "/results/phased.vcf.gz"}}, {"resources": {"memory": "1g"}}, {"reference": "/bundle/genes.gff3.gz"}):
            with self.subTest(options=options), self.assertRaises(TypeError):
                build(**options)

    def test_a_rule_that_would_never_apply_is_refused(self):
        """A mistake in a rule must not look like a variant that needs no confirmation."""
        for confirm, reason in (
            ([], "at least one rule"), ("not_validated", "at least one rule"), ([RULE, RULE], "same name"), ([RULE | {"name": "Not validated"}], "small letters"), ([RULE | {"reason": ""}], "needs a reason"),
            ([RULE | {"reason": 'It is "new".'}], "quotation marks"), ([RULE | {"class": ["small"]}], "unknown condition class"), ([RULE | {"classes": ["snv"]}], "classes .* small, structural"),
            ([RULE | {"classes": "small"}], "classes"), ([RULE | {"tiers": []}], "tiers"), ([RULE | {"why_check": ["unsure"]}], "why_check"), ([RULE | {"modules": ["repeats"], "tiers": ["check"]}], "never apply"),
            ([RULE | {"modules": ["repeat"]}], "module that does not exist: repeat"),
        ):
            with self.subTest(confirm=confirm), self.assertRaisesRegex(ValueError, reason):
                build(confirm=confirm)
        build(confirm=[RULE | {"classes": ["small"], "tiers": ["check"], "why_check": ["conflict"]}, {"name": "repeat", "reason": "It is long.", "modules": ["repeats"]}])

    def test_every_parameter_changes_the_command_and_memory_does_not(self):
        def commands(**options):
            return tuple(target.spec for target in build(**options).targets.values())

        changes = {"min_genotype_quality": 30, "confirm": [RULE | {"tiers": ["check"]}], "evidence": {"modules": {"repeats": "/modules/repeats.json", "modkit": "/modules/modkit.json"}}}
        self.assertEqual(len({commands(), *(commands(**{name: value}) for name, value in changes.items())}), len(changes) + 1)
        self.assertEqual(commands(), commands(resources=Resources(memory="2g")))
        self.assertTrue(all("umask o=" in command for command in commands()))
        self.assertEqual({*build().retained}, {"vcf", "tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes", "metrics", "versions"})
