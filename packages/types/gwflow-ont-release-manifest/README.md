# gwflow-ont-release-manifest

What a release of the pipeline contains. The document `release.json` follows
[release-manifest.schema.json](src/gwflow_ont_release_manifest/release-manifest.schema.json). `content_sha256` identifies its content.

## Make a release

From a clean checkout, with `conda-build` in the base environment of Conda:

```bash
./dev release /shared/releases/1 --bundle /shared/reference/results/bundles/GRCh38_GIABv3/bundle.json
```

The new directory gets this content. **Nothing is published**, and no setting can change that.

| Path | Content |
| --- | --- |
| `release.json` | The manifest. It is written last, so a directory without one does not exist. |
| `channel/` | A local Conda channel: the packages of this repository, and all packages of the lock |
| `images/` | One SIF file for each package with an image. It is a hard link to the shared image, or a copy on another file system. |

- The packages of the lock come from the shared cache, so a second release needs no network.
- Changes that are not committed are refused, also untracked files, and the message names them. The packages are built from the commit.
- `./dev rebuild /shared/releases/1 PREFIX` creates the environment from the directory, without the network. It refuses files that differ from the manifest.
- **Keep the directory.** Nobody can build the same package files and images again, bit by bit. See [below](#what-a-second-build-changes).
- conda-build writes the path of its build directory into every package. That path starts with `TMPDIR`, so set it to a neutral directory if others will get the files.
  The manifest itself has no path, URL, or user name.

## Where each value comes from

The manifest is a record of what was built, so the values come from the built files.

| Part | Source |
| --- | --- |
| `source` | The commit in Git |
| `packages` | A new Conda environment, into which all packages were installed. `code_sha256` covers the files that Python imports there. `benchmark_stage` is from the recipe inside the package. |
| `engine` | The same environment. For `gwflow` and `gwf` it has the same digest of the code, and `conda_package` is the file that this code came from. So it is the gwflow in the lock, and not the one that `./dev gwflow` installed. `apptainer` is the version on the machine that made the release. |
| `environment` | The same environment, after a comparison with `conda-linux-64.lock` |
| `images` | The SIF file. Before that, its definition, its copied files, and its Conda packages are compared with the source, so an outdated image is refused. |
| `images.*.tools` | The Conda records inside the image, for each package that the source asks for by name. For other tools, the command `tool-versions` in the recipe runs in the image. |
| `profiles` | The science profile that was installed, with every value and whether it is provisional |
| `reference_bundle` | The manifest given with `--bundle`, after a comparison with the checksum of every file |

## How a fixed gwflow gets into a release

**Nobody has decided this yet.** The lock names the published gwflow 1.2.0, so every release holds that one. `./dev gwflow DIRECTORY` changes only a worktree, and never a release. A fixed
gwflow can get into a release in two ways:

| Way | What it needs |
| --- | --- |
| The fix is published by the gwflow project | A new version there. Then change `environment.yml` and the tests that name the version, run `./dev lock`, and make a release. |
| We build a Conda package of the fixed source ourselves | Its own version number, because a second 1.2.0 cannot be told apart by name. Somebody who keeps the package and its source. And another rule for locks: `./dev` accepts only packages from `https://conda.anaconda.org`, and downloads them from there. |

Both change `engine.gwflow`, so `./dev compare` names every benchmark stage. An acceptance of the earlier release does not hold for the new one.

## What a second build changes

A small package and a small image were built twice from the same commit. These fields differ, and all others are the same:

| Field | Reason | Use instead |
| --- | --- | --- |
| `packages.*.conda_sha256` | Conda writes the time of the build into the package, and pip the build directory | `code_sha256` |
| `images.*.sif_sha256` | Apptainer writes the time of the build into a label. Conda writes the time of the installation into its history. The files in the SIF have their own times. | `fingerprint`, `locks`, and `tools` |

## What gwflow sees of an environment

gwflow compares the command of a Task, its input files, and its image: the path, size, and modification time. It does not compare the environment. So an environment that is rebuilt
from the manifest plans nothing new, wherever it is, as long as the images stay the same files. A test does this with a small example on local workers.

What a package writes into a command does count, such as an embedded script. `code_sha256` changes with it, and so does the plan. The version of `gwflow-ont-production` is in the
commands of the review and the report. The reference pipeline names an index after a digest that has the version of the package that builds it.

## Compare two releases

```bash
./dev compare /shared/releases/1/release.json /shared/releases/2/release.json
```

This lists what was added, removed, and changed, and the first benchmark stage that each change affects. All later stages follow. The order of names, and another build of the
same source, are no change. [AGENTS.md](../../../AGENTS.md#benchmark-stages) says where the stages come from. A part without a known stage affects everything, and the answer names it.

## Acceptance record

A new manifest never has one. After the validation, a person adds it as `acceptance` with
[gwflow-ont-acceptance attach](../../tools/gwflow-ont-acceptance/README.md#accept-a-release). It follows
[acceptance.schema.json](src/gwflow_ont_release_manifest/acceptance.schema.json), and has:

- the names of the release, and the checksum of the manifest that was accepted;
- the name and the date of the document that people signed;
- the name of the criteria, and the checksum of the evaluation;
- every class of variants in the criteria: whether it can be claimed, the counts, and the bounds.

`content_sha256(manifest)` leaves out `acceptance`, the layout, and the order of the names. So a manifest that changes in any other way loses its acceptance.
[Production](../../pipelines/gwflow-ont-production/README.md#when-a-release-counts-as-accepted) checks the record.

## Test a checkout

Run `./dev check gwflow-ont-release-manifest` from the repository root. The tests of `./dev release` are in [tests/test_release.py](../../../tests/test_release.py), and those of `./dev compare` in
[tests/test_compare.py](../../../tests/test_compare.py).
