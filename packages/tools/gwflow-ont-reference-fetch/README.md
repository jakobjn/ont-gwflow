# gwflow-ont-reference-fetch

Four Tasks and one check for the files of a reference bundle. They use Python 3.12 and no other tool.

- `reference_fetch` gets one published file, checks its [published checksum](#checksums), and optionally decompresses it.
  It retains `outputs["file"]`.
- `reference_samples` lists the samples in graphs and variant files, and fails if a file holds one that is not in the given list.
  It reads the `SN` tags of an rGFA graph, the header of a VCF, or a table with a sample and a contig in each line, and retains
  `outputs["samples"]`. Samples end at the first `#`, as in `HG00097#1#CM094060.1`. Names of another form therefore fail.
- `depth_windows` divides what remains of some regions, after others are left out, into windows for measuring the depth. It retains `outputs["windows"]`, a BED file, and
  `outputs["summary"]` with the number and length of the windows on each chromosome. The [reference pipeline](../../pipelines/gwflow-ont-reference/README.md#the-windows-for-the-depth) explains
  the regions for GRCh38, where the Task needed 200 MB and 1 second.
- `reference_manifest` computes the size and SHA-256 of every file of a release and retains the manifest as
  `outputs["bundle"]`. The [schema](../../types/gwflow-ont-reference-bundle) describes it.
- `load_bundle(path)` returns a `ReferenceBundle`, and raises `BundleError` if any file does not match the manifest.
  It reads every file, which takes minutes for a full-size bundle. A workflow entry file is loaded by every gwflow
  command, so it can pass `checksums=False` to compare only sizes. That misses a replaced file of the same size,
  so check with checksums first, for example in the command that validates a run.

## Checksums

| Form | Where publishers state it |
| --- | --- |
| `md5:`, `sha256:` | In a checksum file, or on the page of the download |
| `git-blob:` | The `sha` that the GitHub API lists for a file of a repository at a tag |
| `s3-etag-8mib:` | The ETag of a file on Amazon S3 that was uploaded in parts of 8 MiB. Other part sizes work too. The ETag ends in the number of parts, which together with the size of the file shows the part size. An ETag without that number is an MD5. |

The ETag was compared with a public file of 12 MB from Amazon S3.

## Nodes without internet access

A source has a URL, or a `copy` that was downloaded before the run. With a URL, the job downloads the file itself.
A download continues after an interruption. The checksum alone identifies the source, so after the Task has completed you can
delete the copy, or switch between the two, and gwflow still reuses the result.

Jobs start without the environment variables of the host. If the nodes reach the internet through a proxy, set
`APPTAINERENV_https_proxy` for the jobs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) fetches a small file from a copy and writes a manifest for it.

## Test a checkout

Run `./dev check gwflow-ont-reference-fetch` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

All targets share one Apptainer image. The starter has one Conda environment
in [envs/runtime](images/runtime/envs/runtime). Add another when tools need
incompatible dependencies. Each directory under `images/runtime/envs/` maps
to `/opt/conda/envs/<directory>` in the image. Use a lowercase letter followed
by lowercase letters, digits, underscores, or hyphens.

For example, to add a separate environment for jq, create
`images/runtime/envs/json/environment.yml` with these contents.

```yaml
name: json
channels:
  - conda-forge
  - nodefaults
dependencies:
  - jq
```

Write the explicit SHA-256 lock on x86-64 Linux, from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-reference-fetch/images/runtime/envs/json
```

Review and commit both files. The build copies the entire `envs/` directory
into the public image and installs from the locks. Keep credentials, private
channels, and unrelated files out of this directory.

Use `micromamba run -p` in each target's tracked command. This activates the
chosen environment for the command and its child processes, including any
package activation scripts. The image sets no global default. For example, with
`input.json` staged and `output.json` declared as an output, use

```python
target << "micromamba run -p /opt/conda/envs/json jq -S . input.json > output.json"
```

For a pipeline, run the whole shell under one activation so every stage
uses the same environment. Enable `pipefail` to propagate failures.

```python
import shlex

pipeline = "jq -c '.[]' input.json | jq -s . > output.json"
target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/json",
                      "bash", "-euo", "pipefail", "-c", pipeline])
```

Add a probe such as `micromamba run -p /opt/conda/envs/json jq --version` to `%test` in
[Apptainer.def](images/runtime/Apptainer.def). Update the sample probe and
Task if you rename or remove `runtime`.

Rebuild and [test the checkout](#test-a-checkout). CI verifies each embedded
lock and the installed packages in its own prefix. Changing any environment
changes the fingerprint of the shared image.
