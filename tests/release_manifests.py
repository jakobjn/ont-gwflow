"""A small manifest of a release, for the tests of whatever reads one. The tests of `./dev release` make a real one."""

import json


def engine(name, version):
    return {"version": version, "code_sha256": "6" * 64, "conda_package": f"{name}-{version}-py_0.conda", "conda_sha256": "7" * 64}


def release_manifest(bundle, *, packages=("gwflow-ont-production",), pipeline="0.1.0", science_profile=1):
    """The manifest of a release that expects the reference bundle in a file."""
    reference = json.loads(bundle.read_text())
    return {
        "schema_version": 1,
        "release": {"pipeline": pipeline, "science_profile": science_profile, "reference_bundle": reference["release"]},
        "source": {"commit": "a" * 40},
        "engine": {"gwflow": engine("gwflow", "1.2.0"), "gwf": engine("gwf", "3.0.0"), "python": "3.12.13", "apptainer": "1.6.0"},
        "environment": {"lock_sha256": "1" * 64, "packages": {"python": {"version": "3.12.13", "build": "h1", "sha256": "2" * 64}}},
        "packages": {name: {"version": pipeline, "build": "py_0", "conda_sha256": f"{number:064x}", "code_sha256": "4" * 64, "requires": {}}
                     for number, name in enumerate(packages, start=0xc0)},
        "images": {},
        "profiles": {"science-profile": {"version": science_profile, "sha256": "5" * 64, "values": {}}},
        "reference_bundle": {
            "release": reference["release"], "basecall_models": reference["basecall_models"],
            "files": {name: {"sha256": file["sha256"], "version": "1"} for name, file in reference["files"].items()},
        },
    }
