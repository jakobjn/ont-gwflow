"""The verdict and the gate on constructed metrics. The commands of the Tasks run here without Apptainer."""

import json
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_quality_gate import Resources, Rule, quality_gate
from gwflow_ont_samples import VERDICT_SCHEMA, schema_problems
from judged import IMAGE, judge, metric, run, verdict_task

DEPTH = Rule(action="Sequence the sample again.", stop_below=30, provisional=True)
CONTAMINATION = Rule(action="Repeat the extraction.", flag_above=0.01, stop_above=0.02)
KARYOTYPE = Rule(action="Report the finding to the laboratory.", expected=("46,XX", "46,XY"), otherwise="flag")


class VerdictTests(unittest.TestCase):
    def assert_outcomes(self, overall, outcomes, rules, *metrics, **options):
        written, verdict, gate = judge(rules, list(metrics), **options)
        self.assertEqual(written.returncode, 0, written.stderr)
        self.assertEqual(schema_problems(verdict, VERDICT_SCHEMA), [])
        self.assertEqual({check["metric"]: check["outcome"] for check in verdict["checks"]}, outcomes)
        self.assertEqual(verdict["outcome"], overall)
        self.assertEqual(gate.returncode, 1 if overall == "stop" else 0, gate.stderr)
        return verdict, gate

    def test_the_verdict_lists_every_check_and_the_other_metrics(self):
        verdict, _ = self.assert_outcomes(
            "flag", {"depth": "pass", "contamination": "flag"}, {"depth": DEPTH, "contamination": CONTAMINATION},
            metric("depth", 31.5), metric("bases", 9), metric("contamination", 0.015))
        self.assertEqual(verdict, {
            "schema_version": 1, "sample": "S1", "gate": "alignment", "outcome": "flag",
            "checks": [
                {"metric": "depth", "value": 31.5, "threshold": {"stop_below": 30}, "provisional": True,
                 "outcome": "pass", "reason": None, "action": None},
                {"metric": "contamination", "value": 0.015, "threshold": {"flag_above": 0.01, "stop_above": 0.02},
                 "provisional": False, "outcome": "flag", "reason": None, "action": "Repeat the extraction."}],
            "information": [metric("bases", 9)], "limitations": []})

    def test_a_limitation_is_stated_beside_the_checks_and_changes_no_outcome(self):
        limitation = "This gate does not look at the ancestry."
        for depth, outcome in ((30, "pass"), (3, "stop")):
            with self.subTest(outcome):
                verdict, _ = self.assert_outcomes(outcome, {"depth": outcome}, {"depth": DEPTH}, metric("depth", depth), limitations=[limitation])
                self.assertEqual(verdict["limitations"], [limitation])

    def test_a_metric_without_a_rule_changes_no_outcome(self):
        for metrics, options, stated in (
            ([metric("bases", 0)], {}, metric("bases", 0)),
            ([metric("bases", None, "No reads.")], {}, metric("bases", None, "No reads.")),
            ([], {"not_measured": {"bases": "No reads."}}, metric("bases", None, "No reads.")),
        ):
            with self.subTest(stated=stated, options=options):
                verdict, _ = self.assert_outcomes("pass", {"depth": "pass"}, {"depth": DEPTH}, metric("depth", 30), *metrics, **options)
                self.assertEqual(verdict["information"], [stated])

    def test_a_value_on_a_limit_passes(self):
        both = Rule(action="Report it.", stop_below=0, flag_below=1, stop_above=2)
        for rule, cases in (
            (DEPTH, ((29.99, "stop"), (30, "pass"))),
            (CONTAMINATION, ((0, "pass"), (0.01, "pass"), (0.0101, "flag"), (0.02, "flag"), (0.0201, "stop"))),
            (both, ((-1, "stop"), (0, "flag"), (0.5, "flag"), (1, "pass"), (2, "pass"), (3, "stop"))),
        ):
            for value, outcome in cases:
                with self.subTest(rule=rule, value=value):
                    self.assert_outcomes(outcome, {"any": outcome}, {"any": rule}, metric("any", value))

    def test_the_worst_check_decides(self):
        rules = {"depth": DEPTH, "contamination": CONTAMINATION, "karyotype": KARYOTYPE}
        _, gate = self.assert_outcomes(
            "stop", {"depth": "stop", "contamination": "pass", "karyotype": "flag"}, rules,
            metric("depth", 0), metric("contamination", 0.001), metric("karyotype", "47,XXY"))
        # The first line says that this is not a crash. The others say why, and what to do.
        first, *rest = gate.stderr.splitlines()
        self.assertRegex(first, "^QUALITY STOP: Sample S1 did not pass the alignment gate")
        self.assertIn("- depth: stop at 0 (stop below 30, provisional). Sequence the sample again.", rest)
        self.assertNotIn("contamination", gate.stderr)
        self.assertIn("verdict.json", gate.stderr)
        self.assertIn("closed", gate.stderr)

    def test_a_check_that_could_not_run_never_passes(self):
        rules = {"depth": DEPTH, "contamination": CONTAMINATION}
        for metrics, options in (
            ([metric("contamination", None, "Too few markers.")], {}),
            ([], {"not_measured": {"contamination": "Too few markers."}}),
        ):
            with self.subTest(options=options):
                verdict, gate = self.assert_outcomes("flag", {"depth": "pass", "contamination": "not_assessed"}, rules,
                                                     metric("depth", 30), *metrics, **options)
                check = verdict["checks"][1]
                self.assertEqual((check["value"], check["reason"]), (None, "Too few markers."))
                self.assertTrue(check["action"])
                self.assertIn("- contamination: not assessed. ", gate.stdout)

    def test_no_job_log_shows_a_finding(self):
        """Other users can often read job logs. So a check of a text names no value, limit, or reason."""
        for otherwise, karyotype, reason, outcome in (
            ("flag", "47,XXY", None, "flag"), ("stop", "47,XXY", None, "stop"), ("flag", None, "chrX has 1.6 copies.", "not_assessed"),
        ):
            with self.subTest(outcome):
                rule = Rule(action="Report the finding to the laboratory.", expected=("46,XX", "46,XY"), otherwise=otherwise)
                written, verdict, gate = judge({"karyotype": rule}, [metric("karyotype", karyotype, reason)])
                self.assertEqual(verdict["checks"][0]["outcome"], outcome)
                log = written.stdout + written.stderr + gate.stdout + gate.stderr
                for private in ("XX", "XY", "copies"):
                    self.assertNotIn(private, log)
                self.assertRegex(log, f"(?m)^- karyotype: {outcome.replace('_', ' ')}. [A-Z]")
                self.assertIn("verdict.json", log)

    def test_a_private_gate_shows_no_check_of_a_sample(self):
        """Where a number or a flag is a finding, the job log says only whether the sample may continue."""
        logs = {}
        for value, outcome in ((0.001, "pass"), (0.015, "flag"), (None, "not_assessed"), (0.03, "stop")):
            with self.subTest(outcome):
                _, verdict, gate = judge({"contamination": CONTAMINATION}, [metric("contamination", value, None if value else "Too few markers.")],
                                         private=True)
                self.assertEqual(verdict["checks"][0]["outcome"], outcome)
                self.assertEqual(gate.returncode, 1 if outcome == "stop" else 0)
                logs[outcome] = gate.stdout + gate.stderr
                for private in ("contamination", "0.0", "flag", "assessed", "Repeat", "markers"):
                    self.assertNotIn(private, logs[outcome])
                self.assertIn("verdict.json", logs[outcome])
        self.assertEqual(logs["pass"], logs["flag"])
        self.assertEqual(logs["pass"], logs["not_assessed"])
        self.assertIn("QUALITY STOP: Sample S1 did not pass the alignment gate", logs["stop"])

    def test_other_users_can_never_read_the_verdict(self):
        target = verdict_task({"depth": DEPTH}).targets["verdict"]
        for umask, mode in ((0o002, 0o660), (0o022, 0o640), (0o077, 0o600)):
            with self.subTest(umask=oct(umask)), tempfile.TemporaryDirectory() as work:
                Path(work, "metrics_0.json").write_text(json.dumps({"schema_version": 1, "metrics": [metric("depth", 30)]}))
                self.assertEqual(run(target, work, umask=umask).returncode, 0)
                self.assertEqual(oct(Path(work, "verdict.json").stat().st_mode & 0o777), oct(mode))

    def test_a_failure_to_judge_shows_no_value(self):
        for rule, value in ((DEPTH, "47,XXY"), (KARYOTYPE, 47), (KARYOTYPE, ["47,XXY"])):
            with self.subTest(value=value):
                written, _, _ = judge({"karyotype": rule}, [metric("karyotype", value)])
                self.assertNotEqual(written.returncode, 0)
                self.assertRegex(written.stderr, "The metric karyotype is not a (text|finite number)")
                self.assertNotIn("47", written.stderr)

    def test_broken_metrics_are_a_technical_failure_and_not_a_verdict(self):
        good = metric("depth", 40)
        for documents, message in (
            ([[]], "no metric depth"), ([[good], [good]], "depth twice"), ([[metric("depth", None)]], "neither a value nor a reason"),
            ([[metric("depth", float("nan"))]], "depth is not a finite number"), ([[metric("depth", "40")]], "depth is not a finite number"),
            ([[metric("depth", True)]], "depth is not a finite number"),
        ):
            with self.subTest(message=message):
                written, _, _ = judge({"depth": DEPTH}, *documents)
                self.assertNotEqual(written.returncode, 0)
                self.assertIn(message, written.stderr)
                self.assertNotIn("QUALITY STOP", written.stderr)

    def test_the_gate_never_passes_a_verdict_that_it_cannot_read(self):
        target = quality_gate(verdict="/results/verdict.json", image=IMAGE).targets["gate"]
        for content in ("", "{}", '{"schema_version": 1, "outcome": "ok", "checks": []}', '{"schema_version": 1, "outcome": "pass"}',
                        '{"schema_version": 2, "outcome": "pass", "checks": [{"outcome": "pass"}]}',
                        '{"schema_version": 1, "outcome": "pass", "checks": [{"outcome": "stop"}]}'):
            with self.subTest(content=content), tempfile.TemporaryDirectory() as work:
                Path(work, "verdict.json").write_text(content)
                result = run(target, work)
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn("QUALITY STOP", result.stderr)
                self.assertFalse(Path(work, "passed.txt").exists())


class DefinitionTests(unittest.TestCase):
    def test_validate_before_submission(self):
        def rule(**fields):
            return Rule(**{"action": "Do it."} | fields)

        for build_invalid in (
            lambda: rule(action="", stop_below=1), lambda: rule(), lambda: rule(stop_below="1"), lambda: rule(stop_below=True),
            lambda: rule(stop_below=float("nan")), lambda: rule(stop_below=2, flag_below=1), lambda: rule(flag_above=2, stop_above=1),
            lambda: rule(stop_below=1, otherwise="flag"), lambda: rule(stop_below=1, expected=("a",), otherwise="flag"),
            lambda: rule(expected=("a",)), lambda: rule(expected=("a",), otherwise="pass"), lambda: rule(expected=(), otherwise="flag"),
            lambda: verdict_task({}), lambda: verdict_task({"Depth x": DEPTH}), lambda: verdict_task({"depth": DEPTH}, documents=0),
            lambda: verdict_task({"depth": DEPTH}, not_measured={"depth": ""}), lambda: verdict_task({"depth": DEPTH}, limitations="No panel."),
            lambda: verdict_task({"depth": DEPTH}, limitations=[""]), lambda: verdict_task({"depth": DEPTH}, image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_results(self):
        self.assertEqual(set(verdict_task({"depth": DEPTH}).retained), {"verdict", "versions"})
        self.assertEqual(set(quality_gate(verdict="/results/verdict.json", image=IMAGE).retained), {"versions"})

    def test_only_analysis_changes_the_command(self):
        def command(rule=DEPTH, **options):
            return verdict_task({"depth": rule}, **options).targets["verdict"].spec

        self.assertNotEqual(command(), command(Rule(action=DEPTH.action, stop_below=31, provisional=True)))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
