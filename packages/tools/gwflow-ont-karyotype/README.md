# gwflow-ont-karyotype

Estimates the number of copies of each chromosome from the depth of an alignment. The method is code of this package, in Python 3.12.

`karyotype(depths=, parameters=KaryotypeParameters(max_copy_deviation=, min_autosome_depth=), resources=, image=)` takes the depth of windows, for example
from [gwflow-ont-mosdepth](../gwflow-ont-mosdepth).

| Output | File | Content |
| --- | --- | --- |
| `karyotype` | `karyotype.json` | The [karyotype document](../../types/gwflow-ont-samples/README.md#karyotype), for the callers |
| `metrics` | `metrics.json` | `karyotype`, `sex`, `x_copies`, and `y_copies`, as a [QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics) |
| `versions` | `versions.json` | The version of Python |

## Method

1. The depth of a chromosome is the median of its windows.
2. The median of the 22 autosomes stands for two copies. So a trisomy does not shift it.
3. A number of copies is clear if it differs from a whole number by at most `max_copy_deviation`.
4. The sex chromosomes are clear if both chrX and chrY are, and the karyotype is clear if all 24 chromosomes are. Otherwise the value is `not_confident`, with a reason.
   At least one copy of chrX is required.
5. `sex` is `male` if there is a clear number of copies of chrY above 0, and `female` if there are 0. It says nothing about the anatomy or the gender of a person.

The [DRAGEN Ploidy Estimator](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-dna-pipeline/ploidy-calling/ploidy-estimator) uses the same
medians, and calls a sex karyotype within 0.5 copies of a whole number. This package leaves a zone between two numbers in which it gives no answer.

If there are no windows, pass `NotMeasured(reason)` instead of `WindowDepths(bed)`. The Task then retains a document that says `not_confident`, so
that a caller always has one.

**The windows** must cover chr1 to chr22, chrX, and chrY. Leave out the pseudoautosomal regions and other sequence that chrX and chrY share,
gaps, and repeats. Otherwise a male sample seems to have too many copies of chrX, and a female sample some of chrY.

## What it cannot see

- A gain or loss of less than half of a chromosome, a balanced rearrangement, and uniparental disomy. It is not a CNV caller.
- A change of all chromosomes together, such as triploidy with two X chromosomes for every two of each autosome
- Mosaicism, unless it moves a chromosome out of the clear zone. A loss of chrY in some blood cells, which is common in older men, makes `sex_chromosomes`
  `not_confident` or, if nearly all cells lost it, `X`.

The method was tested on constructed depths only, and not yet on a real sample. A karyotype is a finding, so other users can read neither file, and the
Task prints nothing.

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
