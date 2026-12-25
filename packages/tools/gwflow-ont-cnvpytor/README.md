# gwflow-ont-cnvpytor

Calls copy-number variants on chrX and chrY from the read depth, with CNVpytor 1.3.2. [gwflow-ont-qdnaseq](../gwflow-ont-qdnaseq) covers chr1 to chr22.

`cnvpytor_calls(alignment=AlignedSample(...), karyotype=, reference=SexChromosomeReference(fasta=, fai=, par_regions=), parameters=CnvpytorParameters(...), resources=, image=)`
takes the [karyotype document](../../types/gwflow-ont-samples/README.md#karyotype) of the sample, and a BED file with the pseudoautosomal regions of chrX and chrY.

| Output | File | Content |
| --- | --- | --- |
| `calls` | `calls.json` | A [depth calls document](../../types/gwflow-ont-samples/README.md#depth-calls) |
| `table` | `cnvpytor.tsv` | Every call of CNVpytor with its statistics. `passed` tells whether it is in `calls`. |
| `versions` | `versions.json` | The version of CNVpytor |

## How it judges chrX and chrY

The job reads the number of copies from the karyotype, so the command and the plan are the same for every sample.

- CNVpytor compares each bin with the normal depth of its chromosome. **The Task calls the pseudoautosomal regions of chrX and the rest of chrX apart**, because a man has two copies of
  the first and one of the second. Called together, they give a false duplication.
- The pseudoautosomal regions of chrY are left out. The reference must mask them, as GRCh38-GIABv3 does, so that the reads of both chromosomes are on chrX. There, the expected copies are
  those of chrX and chrY together.
- `copies` in a call is the depth relative to the normal depth, times the expected copies.
- **A change of a whole chromosome is not a call**, because the depth is compared within a region. The karyotype shows such a change.
- If the karyotype says `not_confident`, the calls are still made, but every `expected_copies` and `copies` is null, and each region has the reason. Such a region has a reason *and* can have calls.
- A chromosome that the karyotype has no copy of, such as chrY of a woman, has a reason and no calls.
- A region with fewer than `min_reads_per_bin` reads for each bin is not assessed, and has a reason.
- The job fails if the alignment is damaged or cut off. CNVpytor itself reports success in that case.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `bin_size` | The size of a bin, in steps of 100 bases |
| `min_reads_per_bin` | Below this mean, a region is not assessed |
| `max_p_value` | The first p-value of CNVpytor must be below this |
| `max_low_mapq_fraction` | The share of reads with a mapping quality of 0 must be below this |
| `max_gap_fraction` | The share of unknown bases in the reference must be below this |

**Bins of 1,000 bases do not work for one copy of a chromosome at 30x.** CNVpytor counts a read once, at its middle. Reads of 12,000 bases at 30x are 1.25 reads for each 1,000 bases on a single
chrX. In a simulation of 30 Mb without any variant, CNVpytor misjudged the normal depth below about 6 reads for each bin, and its false calls covered up to all 30 Mb. With bins of 5,000 bases and
the same reads, there were none.

## What it does not do

- CNVpytor can also use the share of reads at small variants (BAF). The Task does not, because that needs a callset of small variants.
- CNVpytor counts secondary and duplicate records too. The minimap2 Task of this repository writes no secondary records.

## What was tested

The tests run CNVpytor on synthetic reads: the karyotypes XY, XX, and `not_confident`, variants inside and outside the pseudoautosomal regions, too few reads, none, and damaged files.
**It has not run on real reads or on a whole chromosome.** The limits in the example are not validated, and the default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) is a sample with one chrX and one chrY, which lacks 30,000 bases of chrX. The reads come from [synthetic_depth.py](../../../tests/synthetic_depth.py), and have no bases. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-cnvpytor` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-cnvpytor/images/runtime/envs/runtime
```
