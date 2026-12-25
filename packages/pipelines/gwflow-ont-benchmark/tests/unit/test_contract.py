"""Shared package conventions that should survive replacing the sample Task."""

import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class PackageContract(unittest.TestCase):
    def test_package_layout_and_identity(self):
        metadata = tomllib.loads((ROOT / "pyproject.toml").read_text())
        name = metadata["project"]["name"]
        self.assertEqual(name, "gwflow-ont-benchmark")
        module = name.replace("-", "_")
        for path in (
            "README.md", "LICENSE", "conda-recipe/meta.yaml",
            "example/workflow.py", "example/site.toml",
            *(f"src/{module}/{part}" for part in ("__init__.py", "campaign.py", "campaign.schema.json", "basecall-models.json", "register.py", "validate.py")),
        ):
            with self.subTest(path=path):
                self.assertTrue((ROOT / path).read_bytes().strip())
        self.assertIn("noarch: python", (ROOT / "conda-recipe/meta.yaml").read_text())
