# gwflow-ont-release-manifest

This example runs directly on the worker with Python 3.12.

The example Task counts lines in a UTF-8 text file. `TextInput` holds the input path.
`CountParameters.minimum_length` sets the minimum character count after removing
the line ending. Zero includes blank lines. The Task retains `count.txt` as
`outputs["count"]`. The caller owns file discovery, profiles, and resource limits.

The [example](example/workflow.py) loads [profile.toml](example/profile.toml).
From the example directory, run `gwflow run --dry-run --details` with your
configured backend. After `gwflow run` and `gwflow wait`, the sample result
in `results/summary/count.txt` should be `2`. For local execution, start
`gwflow -b local workers -n 2 --max-memory 4g` in the same directory first,
and pass `-b local` before each subcommand.

## Test a checkout

Run `./dev check gwflow-ont-release-manifest` from the repository root. It installs this package,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
