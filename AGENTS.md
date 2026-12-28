# Contributor instructions

Use US English and the Oxford comma. "Task", "Composite Task", "Retained output", "Reuse", and "Instance key"
mean what gwflow's glossary says.

## Commands

| Command | What it does |
| --- | --- |
| `./dev check [PACKAGE...] [-- PYTEST OPTIONS]` | Layout check, install, and tests, for everything or for the named packages. Run it without names before you merge. |
| `./dev new LAYER NAME` | Generate a package from the gwflow template. It passes `./dev check NAME` as generated. |
| `./dev layout` | Only the layer, pin, lock, and image input checks. |
| `./dev affected [BASE]` | Print the packages changed since `BASE` and everything that depends on them, with their image fingerprints. This is what [CI](#continuous-integration) tests. |
| `./dev image PACKAGE` | Build the package's Apptainer image, or find the earlier build, and print its path. |
| `./dev lock DIRECTORY` | Solve `DIRECTORY/environment.yml` and write the lock beside it. Without a directory, the root environment. |
| `./dev install` | Install changed packages, as `check` does. Then `source .env/bin/activate` gives you `gwflow` and `python -m pytest`. |
| `./dev gwflow DIRECTORY` | Use gwflow from a source checkout. See [Environment](#environment). |
| `./dev release DIRECTORY --bundle FILE` | Build every package and image of the commit into a new directory, and write [what was built](packages/types/gwflow-ont-release-manifest/README.md). Publishes nothing. |
| `./dev rebuild DIRECTORY PREFIX` | Create the environment of such a release. |
| `./dev compare OLD NEW` | List what changed between two `release.json` files, and the [benchmark stages](#benchmark-stages) that this affects. |

## Layers

Packages live in `packages/<layer>/<name>/`. A layer uses only the layers below it.

| Layer | Contains | Computation | May use |
| --- | --- | --- | --- |
| `pipelines` | Manifest loading, validation, and registration | None | `composites`, `tools`, `types` |
| `composites` | One package for each Composite Task | None | `composites`, `tools`, `types` |
| `tools` | One package for each tool or pipeline-specific computation | Yes | `types` |
| `types` | Shared records, Instance keys, and manifest models. They never open run files. They may read packaged schemas, profiles, and program text for Tasks. | None | Nothing |

The benchmark's `cpu-hours` command sums Slurm accounting records outside the workflow. Only the operator can query the completed campaign, so no Task can do this during the run.

The layout check reads every import and dependency. It refuses:

- an import or a dependency that crosses these layers, including one tool package using another;
- an import of a package that `pyproject.toml` does not declare;
- a dependency on another package here without its exact version, in both `pyproject.toml`
  (`gwflow-ont-x==0.1.0`) and `conda-recipe/meta.yaml` (`gwflow-ont-x ==0.1.0 py_0`).

Adding a package touches no file outside its own directory. The checks and tests find it by themselves.
Keep it that way: do not add lists of packages to shared files. Leave versions at 0.1.0 until the first
release, because a new version changes the pins of every dependent.

## Package contract

`./dev new` gives every package this shape. Replace the line-counting sample, and keep the structure.

- **Factory.** A tool package exposes one `@task_template` factory, or several closely related ones. It takes
  input records, analysis parameters, resources, and an optional `image`.
- **Separate records.** Inputs, analysis parameters, and resources stay in `inputs.py`, `parameters.py`, and
  `resources.py`. Input records accept a path or a Retained output.
- **Command.** A pure function renders the command. Every value that can change a result appears in its text:
  parameters, thread counts, and heap sizes. gwflow does not track package code, tool versions, or resources.
  Embed small helper scripts in the command, and put larger ones in `images/runtime/`.
- **Closed files.** The first line of every command that handles a sample is `umask o=`, because gwflow protects the results only, and not the files in `work/`.
  No job log shows a finding, a value of the referral, or a sample ID. [tests/test_privacy.py](tests/test_privacy.py) finds a command without that line.
- **Resources.** Only cores, memory, and walltime. Never accept a partition or an account, because a package setting
  overrides the site profile. Changing memory or walltime keeps Reuse. Changing cores starts a fresh attempt.
- **CPU only.** No package accepts a GPU option.
- **Image.** One Apptainer image for each tool package, from a base pinned by digest and environments pinned by lock.
  It must contain Bash, which gwflow needs to start a job. `image-manifest.json` stays `{}` in the source. Only a release fills it in.
  Copy files only from `images/runtime/`, and pin every download in `%post` by checksum. Only a change in that directory
  leads to a new build.
  A tool that has to be compiled needs a definition with two stages. Put the lock of the compiler in a directory beside `envs`, because a release compares every lock in
  `envs` with the finished image. [gwflow-ont-mitoscope](packages/tools/gwflow-ont-mitoscope/images/runtime/Apptainer.def) shows it.
- **Tool version.** Each tool Task also retains the version that the tool reports inside its image.
  The generated sample does not, so add it.
- **Composites.** They take `resources` keyed by child, where unknown and missing keys are errors, and an optional
  `images` mapping. They compute nothing themselves.
- **Names.** Keep aliases and Instance keys short. `Task__target` must fit in 180 characters, and nesting lengthens it.
- **README.** State the tool version, and say so if the real tool has not been run.
- **Release.** `conda-recipe/meta.yaml` can have a section `extra`. `benchmark-stage` is described [below](#benchmark-stages). `tool-versions` is a Bash command for the image
  that prints a line with the name and the version of each tool that no Conda package in the image has. A release is refused if nothing states the versions in an image.

Write image locks with `./dev lock`, not `conda list --explicit`. That command copies the access token
of your Conda configuration into the lock. The layout check refuses such a lock.

## Benchmark stages

`./dev compare` names the first benchmark stage that a change affects, and all stages after it.

| Stage | What it does |
| --- | --- |
| B1 | Turns the public alignments into reads at a chosen depth, and filters them as production does |
| B2 | Aligns the reads in every arm |
| B3 | Calls variants, and scores each caller |
| B4 | Scores the consensus of several callers |
| B5 | Chooses the arm, and how callsets are merged |
| B6 | Decides whether the release is accepted for clinical use |

- **A package** has the earliest stage of the packages that use it. If that is wrong, write `benchmark-stage` in the section `extra` of its own recipe: `B1` to `B6`, or `none`.
  A pipeline orchestrates every stage, so a tool that a pipeline uses directly needs this. `none` counts only as long as no package with a stage uses the package.
- **A value of the science profile and a file of the reference bundle** have their stage in [scripts/benchmark-stages.toml](scripts/benchmark-stages.toml).
- **Everything else affects every stage**: gwflow, gwf, Python, Apptainer, the frontend environment, the basecall models, and any part without a known stage. The answer names the
  last ones. So a missing stage costs time, but a wrong one hides an effect. Look at what the benchmark reads before you write one.

## Tests

Tests observe what an operator can observe: what `validate` accepts, which Tasks gwflow plans, and which files are
retained. They use one seam, the **run directory**, through the command line and `gwflow status --json`.
Repository commands are tested from their command line on small example repositories. Do not add other seams.

Every package keeps the tests from the template:

- `tests/unit/` runs without gwflow workers.
- `tests/integration/run_local.py` runs the package's `example/`: run, wait, clean-up with Reuse, and a changed parameter.
  Update its files and expected results together with the example.

For anything more, use the fixtures `run_directory` and `runtime_image`. Put package tests in
`tests/integration/test_*.py` of the package, and pipeline tests in the pipeline package.
[tests/test_example.py](tests/test_example.py) shows one package, and
[tests/test_run_directory.py](tests/test_run_directory.py) shows several samples.

```python
def test_only_open_samples_are_planned(run_directory):
    run = run_directory(ENTRY_FILE_OR_DIRECTORY, files={"run.json": {...}, "reads.bam": Path(...)})
    run.command("some-validate-command", "run.json")      # any installed command; check=False to allow a failure
    run.env["WORKFLOW_SIF"] = str(run.placeholder_image())  # enough for planning, not for running
    assert run.plan() == {"align__S1": "run"}             # submits nothing
```

| Method | Use |
| --- | --- |
| `plan(*selectors)` | The next action of each Task by name, such as `run`, `reuse`, or `blocked`. Children are named `parent/child`. |
| `run(*selectors)`, `wait(*selectors)` | Submit, and wait. A failed wait raises with the logs of the failed jobs. |
| `status(*selectors)`, `submissions()` | The rows of `status --json`, and the submission of each job. Equal submissions mean nothing was submitted. |
| `gwflow(*args)`, `command(*args)` | Any other command. |
| `write(name, content)`, `results`, `path` | Change an input, and read what was retained. |

`gwflow wait` stops at the first failure in its selection. When one sample may fail, wait on the other
sample's Task by name before you check it.

Plan-only tests cover most behavior and take about a second. Execute only a single package whose own code computes
something. End-to-end runs of a pipeline happen on the HPC.

Tests that need a reference use the finished bundle in [fixtures/reference](fixtures/reference/README.md). It has 100 kb of
chr20 at its GRCh38 coordinates and all of chrM.

An image that is too large for every check is never built by one. Its package has a `tests/stand_in/` directory: a program that stands in for the tool, and
`stand_in.toml` with the package whose small image it runs in. The example then uses both, and a test gets them from the fixture `stand_in`. The
program must refuse options that the real tool does not have. [gwflow-ont-deepvariant](packages/tools/gwflow-ont-deepvariant/README.md#test-a-checkout) is the only one so far.

Run directories go in `/dev/shm`, which uses memory, so keep test files small. Set `ONT_GWFLOW_RUNS` to put them
elsewhere. The released gwflow 1.2.0 must not be used on btrfs. It fails there with "Attempt record access marker
disappeared", and the harness explains that when it happens. A [fixed copy](#environment) works. The harness stops its workers even if the test session is killed, and the next session removes
the directory that was left.

## Continuous integration

`.github/workflows/ci.yml` runs for every pull request. Require only the check `gwflow-ci` before a merge.

| Job | Runs | What it does |
| --- | --- | --- |
| `classify` | Always | `./dev layout`, then `./dev affected` against the base branch |
| `repository` | Always | `./dev check -- tests`: the tests of the commands, the harness, and the workflows |
| One job for each package | For every selected package | `./dev check PACKAGE` |
| `gwflow-ci` | Always | Fails unless every job above passed. Only an empty selection excuses the package jobs. |

- A changed file in a package selects that package and, through the declared dependencies, everything that uses it.
  CI also selects packages whose tests import the affected code or use its images, including through shared test helpers.
  Any other path selects every package, except `AGENTS.md` and `README.md` at the root, which no check reads.
  A push to `main` also selects every package.
- An image is built once for each fingerprint, which covers the files in `images/runtime/` and the build options.
  It leaves out the Apptainer version, so it is the same on every machine. After a change to the pinned Apptainer
  version, delete the cached images if they must be built again.
- The job `repository` also installs conda-build, because it tests `./dev release` on a small example repository.
- Images are kept in the GitHub Actions cache, because nothing is published before the first release. A pull request
  can use the images built on `main` and its own.
- [tests/test_workflows.py](tests/test_workflows.py) keeps the workflows safe: actions pinned by commit, no path filters,
  no `pull_request_target`, no secrets for pull requests, and no job that `gwflow-ci` forgets.

## Environment

- `environment.yml` and `conda-linux-64.lock` define one frontend environment: gwflow 1.2.0, gwf 3.0.0, and Python 3.12.
  `./dev` creates it in `~/.cache/ont-gwflow/envs/`, in a directory named after the lock's checksum. Worktrees with the same lock
  share it, and nothing is ever installed into it.
- The packages of that lock are kept in `~/.cache/ont-gwflow/packages/`, and each file is named by its SHA-256. `./dev` and `./dev release` take them from there, check them, and
  download only what is missing or damaged. You can delete them.
- Each worktree has its own small `.env/` on top, holding installed copies of that worktree's packages. Worktrees therefore
  never replace each other's packages. The copies are not editable installs. `./dev check` and `./dev install` refresh
  the changed ones, so a file missing from the built package shows up in the tests.
- To change the environment, edit `environment.yml`, run `./dev lock`, and commit both. If the lock conflicts in a merge,
  merge `environment.yml`, take either lock, and run `./dev lock` again.
- The lock holds the released gwflow, which the HPC uses. To use a fixed gwflow from a source checkout, run `./dev gwflow DIRECTORY` once in the worktree. It is optional, and it
  affects only that worktree. Repeat it after the source or the lock changes. Every check prints which gwflow it used.
  Delete `.env/` to return to the locked version.
- Images are built once for each fingerprint and shared in `~/.cache/ont-gwflow/images/`, where the fingerprint is the file name.
  Packages with the same image inputs share one file. You can delete them.
  gwflow is validated with Apptainer 1.5.4.

## Departures from the template

`vendor/gwflow-package-template/` is an exact copy of
[MOMA-AUH/gwflow-package-template](https://github.com/MOMA-AUH/gwflow-package-template) at commit
`184ba4a4b708b29410692e8da7e831f55363d853` (tree `970fad5fdfb72f87d982e782aaa83fe5e0ac9b6c`). Do not edit it.
To update it, replace the directory and these two hashes. `scripts/new_package.py` makes the edits below, and stops
if the template no longer matches them.

| Departure | Reason |
| --- | --- |
| No `.github/`, `.gitignore`, `AGENTS.md`, or `environment.yml` in a package | They exist once at the root. GitHub reads workflows only there, and all packages share one environment. |
| No `scripts/`, `docs/releasing.md`, `test_release.py`, or `test_runtime_image.py` in a package | One repository needs one copy of the CI and release scripts, taking the package as an argument. `./dev release` builds all packages together, and publishes nothing. |
| `test_contract.py` checks neither those files nor the workflows | The files are not in the package. `tests/test_workflows.py` checks the workflows. |
| A types package has no example and no `inputs.py`, `parameters.py`, or `resources.py`. A pipeline package has its own modules instead of these. `test_contract.py` checks for what they do have | They define no Task. |
| The image fingerprint covers neither the Apptainer version nor all permission bits | It then depends only on the commit, and not on the machine or the umask. |
| CI does not compare a built image with its locks again | The build reads the locks from a clean copy of `images/runtime/`. `./dev release` compares every image with its source. |
| gwflow 1.2.0 is the minimum, not 1.1.0 | Composite Tasks need it. |
| No project URL and no recipe `home` | The template names a repository for each package. This repository has no public address yet. |
| The README points to `./dev check` and `./dev lock` | They replace the scripts above. |
| Dependencies between packages are pinned to the exact version in this repository | No published channel holds them. The pins record which versions were tested together. |
| Tests run in the worktree's environment, not in a fresh Conda installation of the built package | Building every package for every check is too slow. `./dev release` makes the fresh installation, and runs `pip check` in it. |
| pytest runs the template's unittest files and `run_local.py` | One command runs all packages side by side. The files stay as generated. |

Each package keeps the template's MIT license file. Confirm the license before the first release.
