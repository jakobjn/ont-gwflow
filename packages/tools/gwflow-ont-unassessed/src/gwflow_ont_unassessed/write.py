"""Write the document of each module that does not run. The job carries this text behind that of `ModuleResult`."""

import platform
import sys


def main():
    request = json.loads(sys.argv[1])
    for name, module in request["modules"].items():
        result = ModuleResult(name, request["sample"], module["loci"])
        for locus in module["loci"]:
            result.not_assessed(locus["name"], module["cause"], module["reason"])
        result.write(f"{name}.json")
    Path("versions.json").write_text(json.dumps({"python": platform.python_version()}) + "\n")


main()
