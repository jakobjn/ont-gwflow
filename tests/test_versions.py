"""Every Task retains the version that each tool reports, or fails."""

import re


def test_a_tool_that_cannot_say_its_version_stops_the_job(commands):
    """Bash goes on if a command inside of the arguments of `printf` fails. So a version comes from a variable, which must not be empty."""
    written = {f"{template}: {job}": found[1] for template, job, command in commands
               if (found := re.search(r"printf '\{[^']*'((?:[^>\\]|\\\n)*)> versions\.json", command.replace("'\"'\"'", "'")))}
    assert len(written) > 30
    assert [name for name, values in written.items() if "$(" in values or re.search(r"\$\w", values)] == []
