# gwflow-ont-read-qc

Combines the read metrics of a sample's runs, and compares them with its alignment. samtools 1.25, Python 3.12.

`read_qc(metrics=RunMetrics({"R1": ..., "R2": ...}), alignment=AlignedSample(...), resources=, image=)` takes the
[read metrics](../../types/gwflow-ont-samples/README.md#read-metrics) that the intake Task retained for each run. It retains `metrics.json`, a
[QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics), and `versions.json`.

| Metric | Meaning |
| --- | --- |
| `read_n50` | The N50 of all runs together, rounded down to 100 bases |
| `median_read_quality` | The median of the reads' mean Q-scores in all runs together, rounded down to 0.1 |
| `yield_bases` | The bases of all reads that passed the quality filter |
| `reads` | The number of these reads |
| `aligned_reads` | The reads with a primary alignment |
| `missing_reads` | `reads` minus the reads in the alignment file, aligned or not. It must be 0. A negative number means that the file has too many. |

- The N50 and the median come from the added steps of the runs, because the N50 of a sample cannot be calculated from those of its runs.
- `samtools flagstat` counts the reads in one pass over the file. Secondary and supplementary records are not further reads.
- An alignment without reads gives metrics of 0. A quality gate judges them.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has a sample with two runs and four reads. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-read-qc` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-read-qc/images/runtime/envs/runtime
```
