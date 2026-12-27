# gwflow-ont-gated-alignment

Aligns a sample to GRCh38 with minimap2, measures the result, and stops the sample if it cannot be used. This is one Composite Task.

**It does not verify the identity of the sample.** A swapped sample with good reads passes every check. So confirm the identity in another way before the results are
used.

**No minimum depth is set**, so a sample with a low mean depth can pass. The verdict shows the mean depth of the autosomes as information.

The verdict of every sample states both in `limitations`. They are no flags, because they are the same for all samples.

| Child | Tool package | What it does |
| --- | --- | --- |
| `align` | [minimap2](../../tools/gwflow-ont-minimap2) | Makes one alignment of all runs of the sample |
| `read_qc` | [read-qc](../../tools/gwflow-ont-read-qc) | Combines the read metrics of the runs, and compares the numbers of reads |
| `contamination` | [verifybamid2](../../tools/gwflow-ont-verifybamid2) | Estimates the fraction of reads from another person |
| `depth` | [mosdepth](../../tools/gwflow-ont-mosdepth) | Measures the depth of windows |
| `karyotype` | [karyotype](../../tools/gwflow-ont-karyotype) | Estimates the copies of each chromosome from these windows |
| `verdict` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Retains the [verdict](../../types/gwflow-ont-samples/README.md#verdict) on all metrics. It always succeeds. |
| `gate` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Fails with `QUALITY STOP` if the verdict says stop. Its log names no reason, and is the same after a pass and after a flag. |

**A Task that reads any output of this composite waits for the gate, and never runs after a stop.** The other samples are not affected. The verdict and
all measurements of a stopped sample stay in its results directory, and `gwflow clean` keeps them too.

## Outputs

`bam` and `bai` are the files of an `AlignedSample`. `karyotype` is the [document](../../types/gwflow-ont-samples/README.md#karyotype) that callers read to choose
the ploidy. It exists for every sample that passes, and can say `not_confident`. `verdict`, `depth_windows`, and the metrics and versions of each child,
such as `depth_metrics` and `depth_versions`, are there for later comparisons and for the report. `depth_windows` and the metrics of a check are missing if the check has no
reference files.

## Checks

The limits come from `GateParameters`, and the actions are in [rules.py](src/gwflow_ont_gated_alignment/rules.py).

| Metric | Stop | Flag |
| --- | --- | --- |
| `aligned_reads` | None | |
| `missing_reads` | The alignment has more or fewer reads than the intake counted | |
| `read_n50` | Below `min_read_n50` | |
| `contamination` | Above `stop_contamination` | Above `flag_contamination` |
| `karyotype` | | Anything but `46,XX` and `46,XY` |

**An abnormal karyotype is always a flag**, and never a stop, because it can be the answer to the referral. The run manifest does not state the sex of a person, so nothing compares the
karyotype with it. The value is the number of chromosomes in the reads, and neither a sex that someone stated nor a test for a gene.

**An unclear number of copies gives no karyotype**, and never the nearest normal one. The check is then `not_assessed`, and the sample gets a flag. `information` in the verdict has
the copies of each chromosome with two quantiles, as in `median 1.65, 25% quantile 1.53, 75% quantile 1.72`. If all three are shifted alike, some of the cells can have another number of chromosomes. If they lie
apart, a part of the chromosome differs. [gwflow-ont-karyotype](../../tools/gwflow-ont-karyotype/README.md#what-it-cannot-see) states what stays invisible.

`provisional` in `GateParameters` names the values that have not been validated. The verdict marks every check that uses one of them.

## Checks that cannot run

They are `not_assessed` in the verdict, with the reason, and the outcome is then a flag at best.

| Missing | Not assessed |
| --- | --- |
| `contamination_ud`, `contamination_mu`, and `contamination_bed` | `contamination` |
| `depth_regions` | `karyotype`, whose document says `not_confident`. The verdict also says why there is no `mean_depth`. |

Each tool package describes what its files must contain. `depth_regions` is a BED file with windows on chr1 to chr22, chrX, and chrY, which the
[reference pipeline](../../pipelines/gwflow-ont-reference/README.md#the-windows-for-the-depth) makes.

## Resources and images

`resources` and `images` are mappings by child. The value in `resources` holds plain options, as in a site profile. Unknown children are refused.
The resources of a check without reference files may stay.

A changed limit repeats only `verdict` and `gate`, except for the values that a measurement uses: `min_depth_mapping_quality`, `max_copy_deviation`,
`min_karyotype_depth`, `karyotype_bin_size`, and `karyotype_bin_quantile`.

## Tests

All tools run on invented genomes with 24 chromosomes of 3000 bases: two good samples, one with three copies of chr21, and one without reads. No real reads
were used, and the limits for real samples are not validated. The [example](example/workflow.py) has one good sample, made with [synthetic_sample.py](../../../tests/synthetic_sample.py), and
limits that fit it in [profile.toml](example/profile.toml). Development builds need the images of the tool packages in an `[images]` table there.

Run `./dev check gwflow-ont-gated-alignment` from the repository root. It installs this package and builds the images of the tool packages,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
