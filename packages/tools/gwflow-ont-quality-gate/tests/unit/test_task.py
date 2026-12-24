"""The verdict and the gate on constructed metrics. The commands of the Tasks run here without Apptainer."""

import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_quality_gate import Resources, Rule, StatedValues, quality_gate, quality_verdict
from gwflow_ont_samples import VERDICT_SCHEMA, schema_problems

LAUNCH = "micromamba run -p /opt/conda/envs/runtime python "
IMAGE = "/local/example.sif"
DEPTH = Rule(action="Sequence the sample again.", stop_below=30, provisional=True)
CONTAMINATION = Rule(action="Repeat the extraction.", flag_above=0.01, stop_above=0.02)
KARYOTYPE = Rule(action="Report the finding to the laboratory.", expected=("46,XX", "46,XY"), otherwise="flag")
IDENTITY = Rule(action="Find out which sample was sequenced.", stop_below=0.95)
SEX = Rule(action="Compare with the referral.", stated="sex", otherwise="flag", stop_unless_passed="identity")


def verdict_task(rules, documents=1, sex=None, **options):
    stated = StatedValues({"sex": sex}, {"manifest": "run.json"}) if sex else None
    return quality_verdict(**{
        "sample": "S1", "gate": "alignment", "metrics": [f"/results/{number}/metrics.json" for number in range(documents)],
        "rules": rules, "stated": stated, "image": IMAGE} | options)


def run(target, work):
    """Run the command of a target with the Python of this test."""
    assert target.spec.count(LAUNCH) > 1, target.spec
    return subprocess.run(["bash", "-ec", target.spec.replace(LAUNCH, f"{shlex.quote(sys.executable)} ")], cwd=work,
                          text=True, capture_output=True)


def judge(rules, *documents, sex=None, **options):
    """The completed verdict command, the verdict, and the completed gate command."""
    with tempfile.TemporaryDirectory() as work:
        for number, metrics in enumerate(documents):
            Path(work, f"metrics_{number}.json").write_text(json.dumps({"schema_version": 1, "metrics": metrics}))
        Path(work, "stated.json").write_text(json.dumps({"identity": {"sex": sex}, "files": {"manifest": "run.json"}}))
        written = run(verdict_task(rules, len(documents), sex, **options).targets["verdict"], work)
        if written.returncode:
            return written, None, None
        verdict = json.loads(Path(work, "verdict.json").read_text())
        gate = run(quality_gate(verdict="/results/verdict.json", image=IMAGE).targets["gate"], work)
        assert Path(work, "passed.txt").exists() == (gate.returncode == 0)
        return written, verdict, gate


def metric(name, value, reason=None):
    return {"metric": name, "value": value, "reason": reason}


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
            "information": [metric("bases", 9)]})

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
        self.assertIn("- depth is 0 (stop below 30, provisional). Sequence the sample again.", rest)
        self.assertNotIn("contamination", gate.stderr)
        self.assertIn("closed", gate.stderr)

    def test_a_check_that_could_not_run_never_passes(self):
        rules = {"depth": DEPTH, "contamination": CONTAMINATION}
        for metrics, options in (
            ([metric("contamination", None, "Too few markers.")], {}),
            ([], {"not_assessed": {"contamination": "Too few markers."}}),
        ):
            with self.subTest(options=options):
                verdict, gate = self.assert_outcomes("flag", {"depth": "pass", "contamination": "not_assessed"}, rules,
                                                     metric("depth", 30), *metrics, **options)
                check = verdict["checks"][1]
                self.assertEqual((check["value"], check["reason"]), (None, "Too few markers."))
                self.assertTrue(check["action"])
                self.assertIn("contamination was not assessed. Too few markers.", gate.stdout)

    def test_a_difference_from_the_referral_is_a_flag_only_if_the_identity_passed(self):
        rules = {"sex": SEX, "identity": IDENTITY}
        for sex, identity, expected in (
            ("male", 0.99, ("pass", "pass")), ("female", 0.99, ("flag", "pass")), ("female", 0.5, ("stop", "stop")),
            ("female", None, ("stop", "not_assessed")), ("male", None, ("pass", "not_assessed")),
            ("unknown", 0.99, ("not_assessed", "pass")),
        ):
            with self.subTest(sex=sex, identity=identity):
                overall = "stop" if "stop" in expected else "pass" if set(expected) == {"pass"} else "flag"
                verdict, _ = self.assert_outcomes(
                    overall, dict(zip(("sex", "identity"), expected)), rules, metric("sex", "male"),
                    metric("identity", identity, None if identity else "No genotype."), sex=sex)
                self.assertEqual(verdict["checks"][0]["threshold"], {
                    "expected": [] if sex == "unknown" else [sex], "otherwise": "flag", "stop_unless_passed": "identity"})

    def test_broken_metrics_are_a_technical_failure_and_not_a_verdict(self):
        good = metric("depth", 40)
        for documents, message in (
            ([[]], "no metric depth"), ([[good], [good]], "depth twice"), ([[metric("depth", None)]], "neither a value nor a reason"),
            ([[metric("depth", float("nan"))]], "depth is nan"), ([[metric("depth", "40")]], "depth is '40'"),
            ([[metric("depth", True)]], "depth is True"),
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
            lambda: rule(expected=("a",), stated="sex", otherwise="flag"), lambda: StatedValues({}, {"manifest": "run.json"}),
            lambda: verdict_task({}), lambda: verdict_task({"Depth x": DEPTH}), lambda: verdict_task({"depth": DEPTH}, documents=0),
            lambda: verdict_task({"depth": DEPTH}, not_assessed={"contamination": "No panel."}),
            lambda: verdict_task({"depth": DEPTH}, not_assessed={"depth": ""}), lambda: verdict_task({"sex": SEX}, sex="male"),
            lambda: verdict_task({"sex": SEX, "identity": IDENTITY}), lambda: verdict_task({"depth": DEPTH}, image="relative.sif"),
        ):
            with self.subTest(), self.assertRaises(ValueError):
                build_invalid()

    def test_what_the_referral_states_is_in_no_command(self):
        """Every user of a compute node can read the arguments of its processes."""
        task = verdict_task({"sex": SEX, "identity": IDENTITY}, sex="female")
        self.assertNotIn("female", task.targets["verdict"].spec)

    def test_results(self):
        self.assertEqual(set(verdict_task({"depth": DEPTH}).retained), {"verdict", "versions"})
        self.assertEqual(set(quality_gate(verdict="/results/verdict.json", image=IMAGE).retained), {"versions"})

    def test_only_analysis_changes_the_command(self):
        def command(rule=DEPTH, **options):
            return verdict_task({"depth": rule}, **options).targets["verdict"].spec

        self.assertNotEqual(command(), command(Rule(action=DEPTH.action, stop_below=31, provisional=True)))
        self.assertEqual(command(), command(resources=Resources(memory="2g")))
