"""Shared package conventions that should survive replacing the sample Task."""

import json
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class PackageContract(unittest.TestCase):
    def test_package_layout_and_identity(self):
        metadata = tomllib.loads((ROOT / "pyproject.toml").read_text())
        name = metadata["project"]["name"]
        self.assertEqual(name, "gwflow-ont-candidate-ranking")
        module = name.replace("-", "_")
        self.assertIn("image-manifest.json", metadata["tool"]["setuptools"]["package-data"][module])
        for path in (
            "README.md", "LICENSE", "conda-recipe/meta.yaml",
            "example/workflow.py", "tests/integration/run_local.py",
            "images/runtime/Apptainer.def",
            *(f"src/{module}/{part}.py" for part in ("__init__", "inputs", "parameters", "resources")),
        ):
            with self.subTest(path=path):
                self.assertTrue((ROOT / path).read_bytes().strip())
        self.assertEqual(json.loads((ROOT / "src" / module / "image-manifest.json").read_text()), {})
        self.assertIn("noarch: python", (ROOT / "conda-recipe/meta.yaml").read_text())
