# gwflow-ont-gated-alignment

Aligns a sample to GRCh38 with minimap2, measures the result, and stops the sample if it cannot be used. This is one Composite Task.

| Child | Tool package | What it does |
| --- | --- | --- |
| `align` | [minimap2](../../tools/gwflow-ont-minimap2) | Makes one alignment of all runs of the sample |
| `read_qc` | [read-qc](../../tools/gwflow-ont-read-qc) | Combines the read metrics of the runs, and compares the numbers of reads |
| `identity` | [somalier](../../tools/gwflow-ont-somalier) | Compares the sample with a genotype from an independent assay, and retains a sketch |
| `contamination` | [verifybamid2](../../tools/gwflow-ont-verifybamid2) | Estimates the fraction of reads from another person |
| `depth` | [mosdepth](../../tools/gwflow-ont-mosdepth) | Measures the depth of windows |
| `karyotype` | [karyotype](../../tools/gwflow-ont-karyotype) | Estimates the copies of each chromosome from these windows |
| `verdict` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Retains the [verdict](../../types/gwflow-ont-samples/README.md#verdict) on all metrics. It always succeeds. |
| `gate` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Fails with `QUALITY STOP` if the verdict says stop |

**A Task that reads any output of this composite waits for the gate, and never runs after a stop.** The other samples are not affected. The verdict and
all measurements of a stopped sample stay in its results directory, and `gwflow clean` keeps them too.

## Outputs

`bam` and `bai` are the files of an `AlignedSample`. `karyotype` is the [document](../../types/gwflow-ont-samples/README.md#karyotype) that callers read to choose
the ploidy. It exists for every sample that passes, and can say `not_confident`. `verdict`, `sketch`, `depth_windows`, and the metrics and versions of each child,
such as `depth_metrics` and `depth_versions`, are there for later comparisons and for the report. `sketch`, `depth_windows`, and the metrics of a check are missing if the check has no
reference files.

## Checks

The limits come from `GateParameters`, and the actions are in [rules.py](src/gwflow_ont_gated_alignment/rules.py).

| Metric | Stop | Flag |
| --- | --- | --- |
| `aligned_reads` | None | |
| `missing_reads` | The alignment has more or fewer reads than the intake counted | |
| `read_n50` | Below `min_read_n50` | |
| `mean_depth` of the autosomes | Below `min_mean_depth` | |
| `contamination` | Above `stop_contamination` | Above `flag_contamination` |
| `identity_concordance` | Below `min_identity_concordance` | |
| `karyotype` | | Anything but `46,XX` and `46,XY` |
| `sex`, from the copies of chrY | Not the sex in the referral, and the identity check did not pass | Not the sex in the referral, but the identity check passed |

**Why the sex can be a flag or a stop.** Chromosomes that do not fit the referral have three causes: a swapped sample, an error in the referral, or a finding, such as a
difference of sex development. An independent genotype decides between them. If it agrees, the sample is the right one, so the mismatch must be reported and must not stop the analysis. If it
does not agree, or if there is none, nothing excludes a swap, so the sample stops. Then supply a genotype, or correct the referral.

**Aneuploidy is a flag**, because it can be the answer to the referral.

`provisional` in `GateParameters` names the values that have not been validated. The verdict marks every check that uses one of them.

## Checks that cannot run

They are `not_assessed` in the verdict, with the reason, and the outcome is then a flag at best.

| Missing | Not assessed |
| --- | --- |
| `genotype` | `identity_concordance` |
| `identity_sites` in `GateReferences` | `identity_concordance`, and there is no sketch |
| `contamination_ud`, `contamination_mu`, and `contamination_bed` | `contamination` |
| `depth_regions` | `mean_depth`, `karyotype`, and `sex`. The karyotype document says `not_confident`. |
| A stated sex other than `unknown` | `sex` |

`genotype` is a `Genotype(path, sha256)`. If the file does not fit its checksum, the `identity` job fails with a technical error, and not with a quality stop. There is no verdict then.

Each tool package describes what its files must contain. `depth_regions` is a BED file with windows on chr1 to chr22, chrX, and chrY.

## Resources and images

`resources` and `images` are mappings by child. The value in `resources` holds plain options, as in a site profile. Unknown children are refused.
The resources of a check without reference files may stay.

A changed limit repeats only `verdict` and `gate`, except for the values that a measurement uses: `min_identity_sites`, `min_depth_mapping_quality`,
`max_copy_deviation`, and `min_karyotype_depth`.

## Tests

All tools run on invented genomes with 24 chromosomes of 3000 bases: a good sample, one with three copies of chr21, one without reads, and a swapped one. No real reads
were used, and the limits for real samples are not validated. The [example](example/workflow.py) has one good sample, made with [synthetic_sample.py](../../../tests/synthetic_sample.py), and
limits that fit it in [profile.toml](example/profile.toml). Development builds need the images of the tool packages in an `[images]` table there.

Run `./dev check gwflow-ont-gated-alignment` from the repository root. It installs this package and builds the images of the tool packages,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
