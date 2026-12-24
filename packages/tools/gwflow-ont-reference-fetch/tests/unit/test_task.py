import gzip
import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from gwflow_ont_reference_fetch import (BundledFile, FetchParameters, Resources, SampledFile, SourceFile, reference_fetch,
                                        reference_manifest, reference_samples)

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


def run_offline(target, work):
    """Run the command of a target in a directory, with this Python instead of the one in the image."""
    launch = "micromamba run -p /opt/conda/envs/runtime python "
    assert target.spec.startswith(launch), target.spec
    return subprocess.run(["bash", "-ec", f"{shlex.quote(sys.executable)} {target.spec.removeprefix(launch)}"],
                          cwd=work, text=True, capture_output=True)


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
            self.assertEqual(run_offline(target, work).returncode, 0)
            written = json.loads(Path(work, "bundle.json").read_text())["files"]
        self.assertEqual(written["fasta"]["size"], 3)
        self.assertEqual(written["fasta"]["sha256"], "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
        self.assertEqual(written["index"]["built_by"]["version"], "2.31")


class SamplesTests(unittest.TestCase):
    """The names in the files are those of a Minigraph-Cactus graph."""

    GFA = "S\ts1\tAC\tSN:Z:GRCh38#0#chr1\tSO:i:0\tSR:i:0\nS\ts2\tG\tSN:Z:{}\tSO:i:5\tSR:i:1\nL\ts1\t+\ts2\t+\t0M\n"
    VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\nchr1\t1\t.\tA\tC\t.\t.\t.\tGT\t0\n"
    TABLE = "GRCh38\tchr1\n{}\n"

    def check(self, **contents):
        """Check files given as `format=text`, and return the error and the retained list."""
        files = {kind: SampledFile(f"{kind}.in", kind) for kind in contents}
        task = reference_samples(files=files, samples=["GRCh38", "CHM13", "HG00097"], excluded_contigs=["CHM13#chrY"],
                                 image="/local/example.sif")
        target = task.targets["samples"]
        with tempfile.TemporaryDirectory() as work:
            for kind, text in contents.items():
                self.assertEqual(target.stage_as[f"files/{kind}"], f"{kind}.in")
                Path(work, "files").mkdir(exist_ok=True)
                Path(work, "files", kind).write_bytes(gzip.compress(text.encode()) if kind != "table" else text.encode())
            result = run_offline(target, work)
            path = Path(work, "samples.json")
            return result.stderr, json.loads(path.read_text()) if result.returncode == 0 else None

    def test_every_format_gives_its_samples(self):
        error, samples = self.check(gfa=self.GFA.format("HG00097#1#CM1"), vcf=self.VCF.format("HG00097\tCHM13"),
                                    table=self.TABLE.format("CHM13\tchrX"))
        self.assertEqual((error, samples), ("", {"gfa": ["GRCh38", "HG00097"], "vcf": ["CHM13", "HG00097"],
                                                 "table": ["CHM13", "GRCh38"]}))

    def test_anything_else_is_refused(self):
        for kind, text, problem in (
            ("gfa", self.GFA.format("HG002#1#CM1"), "gfa holds HG002, which is not in the list of its samples"),
            ("vcf", self.VCF.format("HG00097\tHG002"), "vcf holds HG002"),
            ("table", self.TABLE.format("HG002\tCM1"), "table holds HG002"),
            ("gfa", self.GFA.format("id=HG00097.1|CM1"), "gfa holds id=HG00097.1|CM1"),
            ("gfa", "S\ts1\tAC\n", "gfa has the segment s1 without an SN tag"),
            ("gfa", self.GFA.format("CHM13#0#chrY"), "gfa holds CHM13#chrY, which comes from a benchmark sample"),
            ("table", self.TABLE.format("CHM13\tchrY"), "table holds CHM13#chrY"),
            ("vcf", self.VCF.split("#CHROM")[0], "vcf names no sample"),
        ):
            with self.subTest(problem=problem):
                error, samples = self.check(**{kind: text})
                self.assertIn(problem, error)
                self.assertIsNone(samples)

    def test_validate_before_submission(self):
        with self.assertRaisesRegex(ValueError, "gfa, vcf, or table"):
            SampledFile("graph.gbz", "gbz")
        for options in ({"files": {}}, {"samples": []}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                reference_samples(**{"files": {"a": SampledFile("a", "gfa")}, "samples": ["A"], "excluded_contigs": [],
                                     "image": "/local/example.sif"} | options)
