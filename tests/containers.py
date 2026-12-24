"""See the arguments of the containers that a run starts. Every user of a compute node can read such arguments."""

import os
import shutil

from run_directory import BIN


def recording(directory):
    """A PATH for the `env` of a run directory, and the file where every start of Apptainer then leaves its arguments."""
    record, program = directory / "containers.txt", directory / "bin/apptainer"
    program.parent.mkdir()
    program.write_text(f"""#!/bin/bash
printf '%s\\n' "$@" >> '{record}'
exec '{shutil.which("apptainer")}' "$@"
""")
    program.chmod(0o755)
    return os.pathsep.join([str(program.parent), str(BIN), os.environ["PATH"]]), record
