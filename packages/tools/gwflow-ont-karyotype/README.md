# gwflow-ont-karyotype

Estimates the number of copies of each chromosome from the depth of an alignment. The method is code of this package, in Python 3.12.

`karyotype(depths=, parameters=KaryotypeParameters(max_copy_deviation=, min_autosome_depth=, bin_size=, bin_quantile=), resources=, image=)` takes the depth of windows,
for example from [gwflow-ont-mosdepth](../gwflow-ont-mosdepth).

| Output | File | Content |
| --- | --- | --- |
| `karyotype` | `karyotype.json` | The [karyotype document](../../types/gwflow-ont-samples/README.md#karyotype), for the callers |
| `metrics` | `metrics.json` | `karyotype`, and `chr1_copies` to `chry_copies` with the median and the two quantiles of each chromosome, as a [QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics) |
| `versions` | `versions.json` | The version of Python |

**The result is the number of chromosomes in the reads.** It is neither the stated sex of a person nor a test for a gene. XXY, X, XYY, and mosaics exist, and older men can lose
chrY in some of their blood cells. So an unclear number stays `not_confident`. The package never picks the nearer of XX and XY.

## Method

1. Neighboring windows are joined to bins of about `bin_size` bases. The depth of a bin is the mean of its windows, so chance in a few reads hardly counts.
2. The depth of a chromosome is the median of its bins.
3. The median of the 22 autosomes stands for two copies. So a trisomy does not shift it, and no depth of a sample is assumed.
4. The copies of a chromosome are its median, and a low and a high quantile of its bins: `bin_quantile`, and the one as far from the other end.
5. A number of copies is clear if two things hold: the median differs from a whole number by at most `max_copy_deviation`, and both quantiles round to the same whole number.
   Otherwise the reason names the three values.
6. The sex chromosomes are clear if both chrX and chrY are, and the karyotype is clear if all 24 chromosomes are. Otherwise the value is `not_confident`, with a reason.
   At least one copy of chrX is required.

The [DRAGEN Ploidy Estimator](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-dna-pipeline/ploidy-calling/ploidy-estimator) uses the same
medians, and calls a sex karyotype within 0.5 copies of a whole number. This package leaves a zone between two numbers in which it gives no answer.

**A median alone can be clear and wrong.** A woman with an isochromosome Xq has one copy of Xp and three of Xq. Xq has 61% of the windows on chrX, so the median says three copies, as in
XXX. The low quartile says one, so the result is `not_confident`. In a mosaic, the median and both quantiles are shifted alike.

If there are no windows, pass `NotMeasured(reason)` instead of `WindowDepths(bed)`. The Task then retains a document that says `not_confident`, so
that a caller always has one.

**The windows** must cover chr1 to chr22, chrX, and chrY, and be sorted. Leave out the pseudoautosomal regions and other sequence that chrX and chrY share,
gaps, and repeats. Otherwise a male sample seems to have too many copies of chrX, and a female sample some of chrY. The
[reference pipeline](../../pipelines/gwflow-ont-reference/README.md#the-windows-for-the-depth) makes such windows for GRCh38.

## Tests on real reads

We took four people of the 1000 Genomes Project with nanopore reads of R10 flow cells (doi:10.1101/gr.279273.124, `s3://1000g-ont`), and chose each before we saw a depth of that person. They are cell lines.
From each alignment, only parts were read: 49 to 66 kb of every autosome, 0.8 to 1.3 Mb of chrX, and 1.9 to 24 Mb of chrY. The windows, the filter for mapping quality, mosdepth, and
this package were those of the pipeline, with the values of science profile 10. The depth is that of two copies.

| Person | Stated sex | Depth | Copies of chrX | Copies of chrY | `sex_chromosomes` |
| --- | --- | --- | --- | --- | --- |
| HG02334 | Male | 29.1 | 1.05 | 1.10 (quartiles 1.06 and 1.14, 7 bins) | `XY` |
| HG00113 | Male | 32.3 | 1.05 | 0.95 | `XY` |
| HG00693 | Female | 33.7 | 1.95 | 0.00 | `XX` |
| HG00154 | Female | 32.5 | **1.65** | 0.00 (quartiles 0.00 and 0.00, 7 bins) | `not_confident` |

- Where no quartiles are given, what was read fits into one bin. So little of the autosomes was read that the copies of a single one mean nothing here, and the depth of two copies can be 5% off.
- **HG00154 shows what the method does with an unusual sample: it gives no answer rather than a wrong one.** Cells without one of the two copies of chrX would explain the value, as cell lines can
  lose a chromosome. We found no source for that, so it is only a possible explanation.
- **The indexes of 23 people** support this. They give the bytes of the file along each chromosome, but of all reads, without the filter for mapping quality. By that measure, the 11
  men had 0.90 to 0.94 copies of chrX and 0.82 to 0.97 of chrY. Of the 12 women, 10 had 1.72 to 1.82 copies of chrX, HG00154 had 1.52, and GM19238 had 2.13. All 12 had 0.03 to 0.06 of chrY.
- **chrX of HG00154 is shifted along its whole length.** In bins of 1 Mb from the index, the quartiles were 1.53 and 1.72, and the median was 1.64. In HG00693 they were 1.81 and 1.96, and the median
  1.89. That fits a mosaic, and not a change of one part.

## The values

The [science profile](../../types/gwflow-ont-science-profile) of the pipeline has them. All are provisional.

- **Bins of 1 Mb.** chrY has the fewest usable bases, 6.5 Mb, and so 7 bins. Bins of 500 kb gave more false alarms at a low depth.
- **Quartiles.** By the indexes of these four people, the quartiles of normal chromosomes were at most 0.29 copies from the whole number, on chr19. The 10% and 90% quantiles were
  up to 0.59 away, so wider quantiles would make normal chromosomes unclear.
- **From 5x on.** At this depth, the sex chromosomes are stable, and the autosomes nearly so if the reads are not very long. The table has simulated normal samples, 40 for each row with the read lengths of
  HG02334 (an N50 of 27 kb), and 100 for each with four times these lengths. "Real variation" adds how the depth differs along the chromosomes of the four people, by the bytes in their indexes. It
  probably overstates that, because these bytes also hold the methylation tags.

  | N50 | Depth | All autosomes clear, chance only | All autosomes clear, with real variation | XX clear | XY clear |
  | --- | --- | --- | --- | --- | --- |
  | 27 kb | 2 | 100% | 85% | 100% | 97% |
  | 27 kb | 3 | 100% | 93% | 100% | 100% |
  | 27 kb | 5 | 100% | 95% | 100% | 100% |
  | 109 kb | 5 | 100% | **64%** | 100% | 96% |
  | 109 kb | 10 | 100% | 89% | 100% | 100% |
  | 109 kb | 15 | 100% | 95% | 100% | 100% |

  So a normal sample can get a flag for an unclear autosome, most often chr19 or chr22, even at 15x if the reads are very long. We have not simulated more. The columns for XX and XY include the
  real variation. Every row with chance only has 40 samples. There, 2 of 40 men were unclear at 5x with the long reads.
- We also thinned out the real reads of HG02334 on chrY 400 times for each depth. chrY was clear in 93% at 2x, 98% at 5x, and all at 10x.
- **Bins before the median.** In the simulation at 1.5x with the shorter reads, the median over single windows was up to 0.26 copies too low for a man's chrX, and that
  over bins at most 0.04 off.

## What it cannot see

- **A change of less than about a quarter of a chromosome.** The [CNV callers](../../composites/gwflow-ont-cnv-evidence) are there for that.
- **A loss of the whole long arm of chrY.** Only a tenth of the usable windows on chrY lie on the short arm, so a man without Yq looks like `45,X`. The verdict flags that too. If about 30% of the usable
  bases or more are left, the result is `not_confident`.
- A balanced rearrangement, and uniparental disomy
- A change of all chromosomes together, such as triploidy with two X chromosomes for every two of each autosome
- Mosaicism, unless it moves a chromosome out of the clear zone. A loss of chrY in some blood cells makes `sex_chromosomes` `not_confident` or, if nearly all cells lost it, `X`.

A karyotype is a finding, so other users can read neither file, and the Task prints nothing.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has constructed windows of a male sample with three copies of chr21. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-karyotype` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-karyotype/images/runtime/envs/runtime
```
