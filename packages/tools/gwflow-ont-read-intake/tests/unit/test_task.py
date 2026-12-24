import json
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from gwflow_ont_read_intake import FilterParameters, Resources, read_intake
from gwflow_ont_samples import Run

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
RUN = Run.from_json(json.loads((EXAMPLE / "run.json").read_text()))
# Stand-ins for samtools, which only the image has. The first keeps the uncompressed records.
KEEP, FAIL = "#!/bin/sh\ncat > reads.bam\n", "#!/bin/sh\necho 'No space left on device' >&2\nexit 1\n"


def build(run=RUN, **options):
    return read_intake(run=run, **({"parameters": FilterParameters(9), "image": "/local/example.sif"} | options))


class IntakeTests(unittest.TestCase):
    def test_validate_before_submission(self):
        with self.assertRaises(ValueError):
            build(image="relative.sif")
        with self.assertRaises(ValueError):
            build(replace(RUN, records=None))
        with self.assertRaises(TypeError):
            build("run.json")
        for quality in (-1, float("nan"), float("inf"), "9", True):
            with self.subTest(quality=quality), self.assertRaises(ValueError):
                FilterParameters(quality)
        with self.assertRaises(ValueError):
            Resources(cores=0)

    def test_staged_input_and_result(self):
        task = build()
        target = task.targets["filter"]
        self.assertEqual(str(target.image), "/local/example.sif")
        self.assertEqual(set(task.retained), {"reads", "metrics", "records", "versions"})
        *_, command = target.spec.split("micromamba run -p /opt/conda/envs/runtime python -Ic ")
        for name, samtools, message in (("run.json", KEEP, ""), ("run.json", FAIL, "No space left on device"),
                                        ("run_without_second_file.json", KEEP, "are not the ones that were validated")):
            # Exercise the same arguments outside Apptainer for the offline test.
            with self.subTest(name=name, message=message), tempfile.TemporaryDirectory() as work:
                files = json.loads((EXAMPLE / name).read_text())["files"]
                Path(work, "run.json").write_text(json.dumps({
                    "identity": RUN.identity, "files": {str(n): str(EXAMPLE / file["path"]) for n, file in enumerate(files)}}))
                Path(work, "samtools").write_text(samtools)
                Path(work, "samtools").chmod(0o755)
                result = subprocess.run(["bash", "-ec", f"{shlex.quote(sys.executable)} -Ic {command}"], cwd=work, text=True,
                                        env=os.environ | {"PATH": f"{work}:{os.environ['PATH']}"}, stderr=subprocess.PIPE)
                self.assertEqual(result.returncode, 1 if message else 0, result.stderr)
                self.assertIn(message, result.stderr)
                self.assertEqual(Path(work, "metrics.json").exists(), not message)
                if not message:
                    self.assertEqual(json.loads(Path(work, "records.json").read_text()), RUN.identity["records"])
                    self.assertEqual(Path(work, "reads.bam").read_bytes().count(b"MMZ"), 3)

    def test_only_analysis_and_cores_change_the_command(self):
        spec = build().targets["filter"].spec
        self.assertEqual(spec, build(resources=Resources(memory="4g", walltime="12:00:00")).targets["filter"].spec)
        self.assertEqual(spec, build(parameters=FilterParameters(9.0)).targets["filter"].spec)
        self.assertNotEqual(spec, build(parameters=FilterParameters(9.5)).targets["filter"].spec)
        self.assertNotEqual(spec, build(resources=Resources(cores=8)).targets["filter"].spec)
