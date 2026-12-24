import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_reference_fetch import (BundledFile, FetchParameters, Resources, SourceFile, reference_fetch,
                                        reference_manifest)

SOURCE = SourceFile("md5:" + "0" * 32, url="https://example.org/genome.fa.gz", listed_in="reference.json")
MODELS = [{"basecall": "sup@v5.2.0", "modified": "sup@v5.2.0_5mCG_5hmCG@v2",
           "caller_models": {"deepvariant": "ONT_R104"}}]


def fetch(source=SOURCE, filename="genome.fa", decompress=True, **options):
    return reference_fetch(source=source, parameters=FetchParameters(filename, decompress),
                           **({"image": "/local/example.sif"} | options))


def manifest(files=None, models=MODELS, release="test_1", **options):
    files = files or {"fasta": BundledFile("genome.fa", "../genome.fa", source={
        "version": "1", "license": "CC0", "checksum": "md5:" + "0" * 32})}
    return reference_manifest(release=release, files=files, basecall_models=models,
                              **({"image": "/local/example.sif"} | options))


class FetchTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for options in ({"filename": "a/b"}, {"filename": ""}, {"decompress": 1}, {"image": "relative.sif"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                fetch(**options)
        with self.assertRaises(ValueError):
            SourceFile("md5:" + "0" * 32)

    def test_only_analysis_changes_the_command(self):
        spec = fetch().targets["fetch"].spec
        self.assertNotEqual(spec, fetch(decompress=False).targets["fetch"].spec)
        self.assertEqual(spec, fetch(resources=Resources(memory="2g")).targets["fetch"].spec)
        self.assertEqual(spec, fetch(SourceFile(SOURCE.checksum, copy="genome.fa.gz")).targets["fetch"].spec)


class ManifestTests(unittest.TestCase):
    def test_validate_before_submission(self):
        unknown = {"mmi": BundledFile("a.mmi", "a.mmi", built_by={"tool": "minimap2", "from": ["fasta"]}, versions="v")}
        for options, reason in (({"models": []}, "basecall_models"), ({"release": "a/b"}, "release"),
                                ({"files": unknown}, "built from fasta")):
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                manifest(**options)

    def test_staged_inputs_and_result(self):
        files = {"fasta": BundledFile("genome.fa", "../genome.fa", source={
                     "version": "1", "license": "CC0", "checksum": "md5:" + "0" * 32}),
                 "index": BundledFile("genome.mmi", "../genome.mmi", versions="tool-versions.json",
                                      built_by={"tool": "minimap2", "from": ["fasta"]})}
        target = manifest(files).targets["manifest"]
        self.assertEqual(target.stage_as, {"files/fasta": "genome.fa", "files/index": "genome.mmi",
                                           "versions/0.json": "tool-versions.json"})
        with tempfile.TemporaryDirectory() as work:
            contents = {"files/fasta": "abc", "files/index": "", "versions/0.json": '{"minimap2": "2.31"}'}
            for name, content in contents.items():
                Path(work, name).parent.mkdir(exist_ok=True)
                Path(work, name).write_text(content)
            launch = "micromamba run -p /opt/conda/envs/runtime python "
            self.assertTrue(target.spec.startswith(launch), target.spec)
            # Exercise the same arguments outside Apptainer for the offline test.
            subprocess.run(["bash", "-ec", f"{shlex.quote(sys.executable)} {target.spec.removeprefix(launch)}"],
                           cwd=work, check=True)
            written = json.loads(Path(work, "bundle.json").read_text())["files"]
        self.assertEqual(written["fasta"]["size"], 3)
        self.assertEqual(written["fasta"]["sha256"], "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
        self.assertEqual(written["index"]["built_by"]["version"], "2.31")
