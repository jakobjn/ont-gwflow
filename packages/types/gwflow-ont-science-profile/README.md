# gwflow-ont-science-profile

[science-profile.toml](src/gwflow_ont_science_profile/science-profile.toml) holds the parameters that decide the results of the production pipeline, such as the
read-quality cut-off. It is a package of its own so that the benchmark scores the callers with exactly the values that production uses. It is part of the release, so a run
directory cannot override it.

- Each stage has one table, whose names are those of the parameter record in the tool package. `science_parameters("intake")` returns it.
- A value in the `provisional` table of its stage has not been validated by the benchmark. Move it up when it has. `provisional_parameters("alignment_gate")` returns the names of
  such values, and `provisional_values()` those of all stages with their values. Their sources are in comments.
- The model of a caller is not in the profile, because it depends on the basecall model of the reads.
- Raise `version` with every change of a value. `profile_version()` returns it, and each review record and report names it. No calling Task depends on the version, so only the Tasks that use a changed value run again.

## Test a checkout

Run `./dev check gwflow-ont-science-profile` from the repository root. The tests of [gwflow-ont-production](../../pipelines/gwflow-ont-production) check that the
tables fit the parameter records of the tools. See the repository's [contributor instructions](../../../AGENTS.md).
