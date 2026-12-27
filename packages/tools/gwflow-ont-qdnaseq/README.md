# gwflow-ont-qdnaseq

Calls copy-number variants on chr1 to chr22 from the read depth, with QDNAseq 1.46.0. [gwflow-ont-cnvpytor](../gwflow-ont-cnvpytor) covers chrX and chrY.

`qdnaseq_calls(alignment=AlignedSample(...), bins=, parameters=QdnaseqParameters(...), resources=, image=)` takes a file with the bins of QDNAseq, such as one from the R package
[QDNAseq.hg38](https://github.com/asntech/QDNAseq.hg38). It holds the GC content, the mappability, and a blacklist for each bin. The job downloads nothing.

| Output | File | Content |
| --- | --- | --- |
| `calls` | `calls.json` | A [depth calls document](../../types/gwflow-ont-samples/README.md#depth-calls) |
| `bins` | `bins.tsv.gz` | The reads, the corrected copies, and the copies of its segment, for each bin that is used |
| `versions` | `versions.json` | The versions of QDNAseq and R |

- The steps are those of the QDNAseq vignette: count, filter, correct for GC content and mappability, normalize, smooth, segment, and call. A segment is a call if its copies are below `loss_below` or
  above `gain_above`.
- **2 copies are the median of the whole genome**, so an additional chromosome 21 is one long duplication. Bins on chrX and chrY never count.
- QDNAseq divides by the median bin. If at least half of the bins have no reads, nothing is assessed: there are no calls, and each chromosome has the reason. An alignment without reads is such a sample.
- **The bins that QDNAseq does not use have a reason in `regions`**, so that they do not look normal. The reference has no bases there, or the file with the bins has them on its blacklist or as unusual in many people.
- The job fails if the alignment is damaged or cut off. QDNAseq itself reports success in that case, and counts the reads before the damage.
- What QDNAseq prints goes to `qdnaseq.log` in the work directory of the job, which other users cannot read.
- **Segments use the square root of the depth** (`transformFun = "sqrt"`), as in the QDNAseq vignette, and not the default logarithm. It suits bins with few reads. In a simulation without variants
  at a low depth, the logarithm called whole chromosomes, and the square root called nothing.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `min_mapping_quality` | `minMapq` of `binReadCounts`. A read counts once, in the bin where it starts. |
| `segment_alpha`, `segment_undo_sd` | `alpha` and `undo.SD` of `segmentBins` |
| `loss_below`, `gain_above` | The limits of a call, in copies |

## Which bins to use

The size of the bins is that of the file. The best one depends on the depth and on the length of the reads, because a read counts once. The [vignette of
QDNAseq](https://bioconductor.org/packages/release/bioc/vignettes/QDNAseq/inst/doc/QDNAseq.pdf) uses 15,000 bases, for genomes at a very low depth. In simulations with the bins of chr17 to chr22:

| Bins | Reads for each 1,000 bases | Found |
| --- | --- | --- |
| 15,000 bases | 0.25 and 0.5 | Nothing, also nothing false |
| 15,000 bases | 1.25 and 2.5 | A duplication of 300,000 bases. At 1.25 also a deletion of one copy of 100,000 bases. |
| 15,000 bases | 5 and 10 | These two, a deletion of one copy of 50,000 bases, and a duplication of 100,000 bases |
| 5,000 bases | 2.5 | Deletions of one copy of 50,000 and 100,000 bases, and the duplication of 300,000 bases |
| 1,000 bases | 2.5 | Neither the deletion of 100,000 bases nor the duplication of 300,000 bases |

A genome at 30x has 2.5 reads for each 1,000 bases if the mean read has 12,000 bases. This was one sample for each row, with random reads, so real data can differ.

The mappability in the files of QDNAseq.hg38 is that of **reads of 50 bases**. Long reads map to more places, so some bins are corrected or left out without need. There are no bins for long reads.

## What was tested

The tests run QDNAseq on synthetic reads and synthetic bins: a deletion, a duplication, no variant, a low depth, mostly empty bins, no reads, and damaged files. The simulations above used the real bins, and
synthetic reads. With the file of 15,000 bases that
the [human release](../../pipelines/gwflow-ont-reference) names, the program of this package also ran by hand on random reads for all of chr1 to chr22, with 1 read for each 1,000 bases. It found the two changes of
3,000,000 bases in them, and nothing else. **It has not run on real reads.** The limits in the example are not validated, and the default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has a deletion on chr20 and a duplication on chr21. The reads come from [synthetic_depth.py](../../../tests/synthetic_depth.py), and have no bases. The bins are invented. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-qdnaseq` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-qdnaseq/images/runtime/envs/runtime
```
