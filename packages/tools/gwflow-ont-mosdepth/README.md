# gwflow-ont-mosdepth

Measures the depth of an alignment with mosdepth 0.3.14, in the windows of a file or in equal bins.

## Windows

`mosdepth_windows(alignment=AlignedSample(...), windows=, parameters=DepthParameters(min_mapping_quality=), resources=, image=)` takes a BED file with windows.

| Output | File | Content |
| --- | --- | --- |
| `windows` | `depth.regions.bed.gz` | The windows, with their mean depth in the last column |
| `metrics` | `metrics.json` | `mean_depth`, as a [QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics) |
| `versions` | `versions.json` | The version of mosdepth |

- `mean_depth` is the mean of all bases in the windows on chr1 to chr22. A window on another chromosome does not count.
  Leave gaps out of the windows, because their depth is 0.
- Windows without an autosome fail the Task.

## Equal bins

`mosdepth_bins(alignment=, bin_size=, parameters=, resources=, image=)` divides every chromosome into bins, for callers of copy-number variants.

| Output | File | Content |
| --- | --- | --- |
| `bins` | `depth.regions.bed.gz` | The bins, with their mean depth in the last column |
| `summary` | `depth.mosdepth.summary.txt` | mosdepth's summary of each chromosome. It leaves out a chromosome without reads. |
| `versions` | `versions.json` | The version of mosdepth |

## Both

- An alignment counts if it reaches `min_mapping_quality`. Supplementary alignments count, because long reads often have them. Unmapped, secondary,
  duplicate, and failed records do not. That is mosdepth's default.
- mosdepth looks at every deletion in a read (it runs without `--fast-mode`). Otherwise the many small deletions in nanopore reads would count as covered.
- An alignment without reads gives a depth of 0. A damaged or cut-off alignment fails the job.
- mosdepth needs 4 bytes of memory for each base of the longest chromosome, so about 1 GB for a human genome.
- The depth of chrX and chrY shows the sex of a person, so other users cannot read the files. mosdepth prints no depth.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has five windows and eight constructed records, whose depth is worked out by hand in the test. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-mosdepth` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-mosdepth/images/runtime/envs/runtime
```
