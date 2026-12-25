"""Read what is installed in a Conda environment with this repository's packages."""

import json
import tomllib
from pathlib import Path

from workspace import PREFIX, run, sha256

PROFILE = "science-profile"
ENGINE = "gwflow", "gwf"
# The environment identifies its own code, with the functions that later compare an installation with the manifest.
IDENTIFY = "import json, sys; from gwflow_ont_production.installation import installed_code; print(json.dumps(installed_code(sys.argv[1:])))"
COMPARE = "import json, sys; from gwflow_ont_production.installation import installation_problem; sys.exit(installation_problem(json.load(open(sys.argv[1]))))"


def check_installation(prefix, manifest):
    """Refuse an environment that does not run the code in a release manifest."""
    run([prefix / "bin/python", "-Ic", COMPARE, manifest])


class Installed:
    """The packages of an environment, as Conda recorded them when it installed them."""

    def __init__(self, prefix):
        records = [json.loads(path.read_text()) for path in prefix.glob("conda-meta/*.json")]
        self.records = {record["name"]: record for record in records}
        self.prefix = prefix
        self.site_packages = prefix / f"lib/python{'.'.join(self.records['python']['version'].split('.')[:2])}/site-packages"
        self.names = sorted(name for name in self.records if name.startswith(PREFIX))
        for name in (*self.names, *ENGINE):
            if others := {path.relative_to(self.site_packages).parts[0] for path in self.files(name)} - {name.replace("-", "_")}:
                raise ValueError(f"{name} installs {', '.join(sorted(others))} beside its own module, which the manifest would not identify")
        self.code = json.loads(run([prefix / "bin/python", "-Ic", IDENTIFY, *self.names, *ENGINE]))

    def engine(self):
        """What plans and runs the Tasks. The locked Conda packages have their code, and not a source checkout."""
        found = {"python": self.records["python"]["version"]}
        for name in ENGINE:
            record = self.records[name]
            found[name] = {"version": record["version"], "code_sha256": self.code[name], "conda_package": record["fn"], "conda_sha256": record["sha256"]}
        return found

    def others(self):
        """The packages from elsewhere."""
        return {name: {key: record[key] for key in ("version", "build", "sha256")}
                for name, record in self.records.items() if name not in self.names}

    def packages(self):
        """The packages of this repository."""
        found = {}
        for name in self.names:
            record = self.records[name]
            needs = (need.partition(" ") for need in record["depends"])
            found[name] = {
                "version": record["version"], "build": record["build"], "conda_sha256": record["sha256"], "code_sha256": self.code[name],
                "requires": {needed: pin for needed, _, pin in needs if needed.startswith(PREFIX)},
            }
            if stage := self.extra(name).get("benchmark-stage"):
                found[name]["benchmark_stage"] = stage
        return found

    def files(self, name):
        """The files of the Python modules of a package, without what pip writes about them."""
        paths = (self.prefix / file for file in self.records[name]["files"])
        return [path for path in paths if path.is_relative_to(self.site_packages)
                and not path.relative_to(self.site_packages).parts[0].endswith(".dist-info")]

    def extra(self, name):
        """The section `extra` of the recipe that a package was built with. Conda keeps it in the package."""
        return json.loads(Path(self.records[name]["extracted_package_dir"], "info/about.json").read_text())["extra"]

    def profiles(self):
        return {path.stem: profile(path) for name in self.names for path in self.files(name) if path.name == f"{PROFILE}.toml"}


def profile(path):
    """A profile with its values by stage and name. Whether a value is provisional is a mark on it, and not a part of its name."""
    content = tomllib.loads(path.read_text())
    values = {}

    def collect(table, name, provisional):
        for key, value in table.items():
            if key == "provisional":
                collect(value, name, True)
            elif isinstance(value, dict):
                collect(value, [*name, key], provisional)
            else:
                values[".".join([*name, key])] = {"value": value, "provisional": provisional}

    version = content.pop("version")
    collect(content, [], False)
    return {"version": version, "sha256": sha256(path), "values": values}
