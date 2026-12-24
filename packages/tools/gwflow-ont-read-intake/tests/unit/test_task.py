import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from gwflow_ont_read_intake import Resources, read_intake
from gwflow_ont_samples import Run

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
RUN = Run.from_json(json.loads((EXAMPLE / "run.json").read_text()))


def build(run=RUN, **options):
    return read_intake(run=run, **({"image": "/local/example.sif"} | options))


class IntakeTests(unittest.TestCase):
    def test_validate_before_submission(self):
        with self.assertRaises(ValueError):
            build(image="relative.sif")
        with self.assertRaises(ValueError):
            build(replace(RUN, records=None))
        with self.assertRaises(TypeError):
            build("run.json")

    def test_staged_input_and_result(self):
        task = build()
        target = task.targets["verify"]
        self.assertEqual(str(target.image), "/local/example.sif")
        self.assertEqual(set(task.retained), {"records", "versions"})
        *_, command = target.spec.split("micromamba run -p /opt/conda/envs/runtime python -Ic ")
        with tempfile.TemporaryDirectory() as work:
            # Exercise the same arguments outside Apptainer for the offline test.
            for name, code in (("run.json", 0), ("run_without_second_file.json", 1)):
                files = json.loads((EXAMPLE / name).read_text())["files"]
                Path(work, "run.json").write_text(json.dumps({
                    "identity": RUN.identity, "files": {str(n): str(EXAMPLE / file["path"]) for n, file in enumerate(files)}}))
                result = subprocess.run(["bash", "-ec", f"{shlex.quote(sys.executable)} -Ic {command}"], cwd=work,
                                        stderr=subprocess.PIPE)
                self.assertEqual(result.returncode, code, result.stderr)
                if not code:
                    self.assertEqual(json.loads(Path(work, "records.json").read_text()), RUN.identity["records"])

    def test_only_analysis_changes_the_command(self):
        spec = build().targets["verify"].spec
        self.assertEqual(spec, build(resources=Resources(memory="4g")).targets["verify"].spec)
