"""Commands for working on this repository. Run them with `./dev`."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

from affected import affected as affected_packages
from compare import compare as compare_releases
from image import fingerprint, runtime_image
from install import gwflow_origin, install as install_packages, install_gwflow
from lock import write_lock
from new_package import new_package
from release import rebuild as rebuild_environment, write_release
from workspace import LAYERS, ROOT, layout_problems, packages


def package_directory(name):
    for package in packages():
        if package.name == name:
            return package.path
    raise argparse.ArgumentTypeError(f"no package {name}")


def new(args):
    print(new_package(args.layer, args.name).relative_to(ROOT))


def layout(args):
    problems = layout_problems()
    print("\n".join(problems) or "The package layers, pins, and locks are in order.", flush=True)
    return bool(problems)


def install(args):
    changed, removed = install_packages()
    print(f"Installed {', '.join(changed) or 'nothing'}. Removed {', '.join(removed) or 'nothing'}. "
          f"Using {gwflow_origin()}.", flush=True)


def gwflow(args):
    install_gwflow(args.source)
    print(f"Using {gwflow_origin()}. Delete .env to return to the locked version.")


def check(args):
    if layout(args):
        return 1
    install(args)
    return subprocess.run([sys.executable, "-m", "pytest", "--no-header", "-q", "-n", "4", "--dist", "worksteal",
                           *args.pytest, *args.packages], cwd=ROOT).returncode


def affected(args):
    print(json.dumps([{"package": package.name, "image": fingerprint(package.path)}
                      for package in affected_packages(args.base)]))


def image(args):
    print(runtime_image(args.package))


def release(args):
    print(write_release(args.directory, args.bundle))


def rebuild(args):
    rebuild_environment(args.release, args.prefix)


def compare(args):
    print(*compare_releases(args.old, args.new), sep="\n")


def lock(args):
    print(write_lock(args.directory))


def main():
    parser = argparse.ArgumentParser(prog="./dev", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")

    def command(function, help):
        subparser = commands.add_parser(function.__name__, help=help, description=help)
        subparser.set_defaults(function=function)
        return subparser

    subparser = command(check, "Check the layout, install the packages, and run the tests.")
    subparser.add_argument("packages", nargs="*", type=package_directory, metavar="PACKAGE",
                           help="Test only these packages. The default is everything. Options after -- go to pytest.")
    subparser = command(new, "Generate a package from the gwflow template.")
    subparser.add_argument("layer", choices=LAYERS)
    subparser.add_argument("name", help="For example gwflow-ont-minimap2")
    command(layout, "Check only the package layers, version pins, and locks.")
    command(install, "Install changed packages into this worktree's .env. `check` does this too.")
    subparser = command(gwflow, "Install gwflow from a source checkout over the locked one, in this worktree only.")
    subparser.add_argument("source", metavar="DIRECTORY")
    subparser = command(affected, "Print as JSON the packages changed since BASE and everything that depends on them.")
    subparser.add_argument("base", nargs="?", metavar="BASE", help="A commit or branch. The default selects everything.")
    subparser = command(image, "Build a package's Apptainer image, or find the earlier build, and print its path.")
    subparser.add_argument("package", type=package_directory, metavar="PACKAGE")
    subparser = command(release, "Build every package and image, and write the manifest of what was built. Publishes nothing.")
    subparser.add_argument("directory", type=Path, metavar="DIRECTORY", help="A new directory for the release")
    subparser.add_argument("--bundle", type=Path, required=True, metavar="FILE", help="The manifest of the reference bundle that the release expects")
    subparser = command(rebuild, "Create the environment of a release from the packages in its directory.")
    subparser.add_argument("release", type=Path, metavar="DIRECTORY", help="The directory that `release` made")
    subparser.add_argument("prefix", type=Path, metavar="PREFIX", help="A new directory for the Conda environment")
    subparser = command(compare, "List what changed between two releases, and the benchmark stages that this affects.")
    subparser.add_argument("old", type=Path, metavar="OLD", help="The `release.json` of the earlier release")
    subparser.add_argument("new", type=Path, metavar="NEW", help="The `release.json` of the later release")
    subparser = command(lock, "Solve DIRECTORY/environment.yml and write the explicit lock beside it.")
    subparser.add_argument("directory", nargs="?", default=ROOT, metavar="DIRECTORY")
    arguments = sys.argv[1:]
    end = arguments.index("--") if "--" in arguments else len(arguments)
    args = parser.parse_args(arguments[:end])
    args.pytest = arguments[end + 1:]
    try:
        return args.function(args)
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    sys.exit(main())
