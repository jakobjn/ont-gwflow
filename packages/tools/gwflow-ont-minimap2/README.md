# gwflow-ont-minimap2

Two Tasks around minimap2 2.31 and samtools 1.25. `minimap2_index` prepares a reference, and `minimap2_align` aligns the
filtered reads of one sample to it.

## Index a reference

`minimap2_index` takes an uncompressed reference and retains:

| Output | File |
| --- | --- |
| `minimap2_index` | `genome.mmi`, built with the preset in `IndexParameters` |
| `fai`, `dict` | `genome.fa.fai` and `genome.dict` |
| `versions` | `versions.json`, with the versions that both tools report |

The preset fixes the k-mer and window sizes in the index. minimap2 ignores those of the preset it aligns with, so
`minimap2_align` refuses an index that was built with another preset. The default is `lr:hq`, for accurate nanopore reads.
`map-ont` is the other choice.

## Align a sample

`minimap2_align` takes `SampleReads` of [gwflow-ont-samples](../../types/gwflow-ont-samples): the sample key, and one uBAM file for each
run. It aligns and sorts every run in a job of its own, and then merges the runs, also when there is only one.

| Output | File |
| --- | --- |
| `bam` | `alignment.bam`, sorted by position. It holds the reads that did not align too. |
| `bai` | `alignment.bam.bai` |
| `versions` | `versions.json` |

`bam` and `bai` are the files of an `AlignedSample`, which the callers take.

- **Read groups.** Each run has one, which is the first read group in its file with `SM` changed to the sample key. Oxford Nanopore writes
  the sample ID as `LB`, and the barcode, if there is one, as `SM`, while the callers name a sample by `SM`.
- **Tags.** Every record of a read carries all the tags of the delivered read, such as `qs`, `MM`, and `ML`. The
  [specification](https://samtools.github.io/hts-specs/SAMtags.pdf) counts `MM` and `ML` in the direction of sequencing, so they
  stay the same on the reverse strand. They are valid only beside all the bases of a read. Supplementary records are therefore soft-clipped (`-Y`).
- **Secondary alignments** are left out, because minimap2 writes them without bases. This does not change the other records.
- **Runs without reads** are accepted. They keep their read group. A sample without reads gives an alignment with only a header.
- **Header.** It names the minimap2 command of every run. The `@PG` line of the basecaller is lost on the way through FASTQ, but the
  read group still names its models.

**Privacy.** Every user of a compute node can read the arguments of its processes. minimap2 therefore gets only the ID of the read group,
and the other fields, such as the sample ID in `LB`, reach the header from a file. The header of `alignment.bam` still holds the sample ID.

**Resources.** `AlignResources` applies to each run's job. Sorting takes at most 8 GB of the memory: 2 GB for each of up to 4 threads. The
defaults of 16 cores, 40 GB, and 24 hours are estimates for a human genome. Oxford Nanopore's
[wf-human-variation](https://github.com/epi2me-labs/wf-human-variation) gives a similar command 31 GB. Merging uses up to 4 cores and 1 GB.

**Tested** with both real tools on synthetic reads: a few at a time on the example's reference of 1,500 bases. Neither Task has been run
on a human genome, and the alignment has not been run on real reads.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) indexes a small reference and aligns two runs, with the settings in
[profile.toml](example/profile.toml). [make_reads.py](example/make_reads.py) writes the reads again.

## Test a checkout

Run `./dev check gwflow-ont-minimap2` from the repository root. It installs this package and builds its image,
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
./dev lock packages/tools/gwflow-ont-minimap2/images/runtime/envs/json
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
