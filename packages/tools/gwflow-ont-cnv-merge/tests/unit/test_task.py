import unittest

from gwflow_ont_cnv_merge import CALLERS, MergeParameters, Resources, merge_cnvs

CALLS = {caller: f"/{caller}/calls.json" for caller in CALLERS}


def build(calls=CALLS, not_assessed={}, min_overlap=0.5, fai="/bundle/genome.fa.fai", resources=Resources(), image="/local/example.sif"):
    return merge_cnvs(calls=calls, not_assessed=not_assessed, fai=fai, parameters=MergeParameters(min_overlap), resources=resources, image=image)


def without(*callers):
    return {caller: path for caller, path in CALLS.items() if caller not in callers}


class MergeTests(unittest.TestCase):
    def test_every_caller_has_calls_or_a_reason(self):
        build(without("spectre"), {"spectre": "Switched off."})
        build({}, dict.fromkeys(CALLERS, "Switched off."))
        for calls, reasons in ((without("spectre"), {}), (CALLS, {"spectre": "Switched off."}), (CALLS | {"other": "calls.json"}, {}),
                               (without("spectre"), {"spectre": ""}), (CALLS | {"spectre": None}, {})):
            with self.subTest(calls=calls, reasons=reasons), self.assertRaises(ValueError):
                build(calls, reasons)

    def test_validate_before_submission(self):
        for options in ({"min_overlap": 0}, {"min_overlap": 1.1}, {"min_overlap": "0.5"}, {"min_overlap": True}, {"fai": None}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                build(**options)
        with self.assertRaises(TypeError):
            build(resources={"memory": "1g"})

    def test_staged_inputs_and_results(self):
        task = build()
        self.assertEqual(task.targets["merge"].stage_as, {f"{caller}.json": path for caller, path in CALLS.items()} | {
            "genome.fa.fai": "/bundle/genome.fa.fai"})
        self.assertEqual(set(task.retained), {"cnvs", "vcf", "tbi", "versions"})

    def test_only_analysis_changes_the_command(self):
        def command(**options):
            return build(**options).targets["merge"].spec

        self.assertNotEqual(command(), command(min_overlap=0.6))
        self.assertNotEqual(command(), command(calls=without("spectre"), not_assessed={"spectre": "Switched off."}))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
