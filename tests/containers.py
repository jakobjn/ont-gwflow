"""Stand in front of the containers that a run starts, to see their arguments or to take their network away."""

import os
import shutil

from run_directory import BIN


def recording(directory):
    """A PATH for the `env` of a run directory, and the file where every start of Apptainer then leaves its arguments. Every user of a compute node can read such arguments."""
    record = directory / "containers.txt"
    return _in_front(directory, f"""printf '%s\\n' "$@" >> '{record}'"""), record


def without_network(directory):
    """A PATH for the `env` of a run directory whose containers then have no network, and the file where each of them leaves the names of its network interfaces."""
    record = directory / "networks.txt"
    return _in_front(directory, f"""
if [ "$1" = exec ]; then
    shift
    set -- exec --net --network none "$@"
    for argument in "$@"; do
        case "$argument" in *.sif) "$apptainer" exec --net --network none "$argument" cat /proc/net/dev | sed '1,2d; s/:.*//; s/ //g' >> '{record}' ;; esac
    done
fi"""), record


def _in_front(directory, lines):
    program = directory / "bin/apptainer"
    program.parent.mkdir()
    program.write_text(f"""#!/bin/bash
apptainer='{shutil.which("apptainer")}'
{lines}
exec "$apptainer" "$@"
""")
    program.chmod(0o755)
    return os.pathsep.join([str(program.parent), str(BIN), os.environ["PATH"]])
