# gwflow-ont-somalier

Compares the genotypes of an alignment with those of an independent assay of the same person. somalier 0.3.7, htslib 1.25.

`somalier_identity(alignment=AlignedSample(...), sites=IdentitySites(...), genotype=, parameters=IdentityParameters(min_sites=), resources=, image=)`

| Output | File | Content |
| --- | --- | --- |
| `sketch` | `sample.somalier` | The allele counts at the sites. It is retained for every sample, so that the samples of a family can be compared later. |
| `metrics` | `metrics.json` | The metrics below, as a [QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics) |
| `versions` | `versions.json` | The versions of somalier and htslib |

| Metric | Meaning |
| --- | --- |
| `identity_concordance` | somalier's `concordance`. It compares homozygous genotypes, and is stretched so that good pairs of the same person are near 1. |
| `relatedness` | somalier's `relatedness`: about 1 for the same person, 0.5 for a parent, child, or sibling, and 0 for other people |
| `identity_sites` | The number of sites with a genotype in both |

somalier's [documentation](https://github.com/brentp/somalier/blob/v0.3.7/cancer-concordance-contamination.md) says that the concordance should be above 0.95 for good
samples of one person, and below 0.4 for two people. In the tests with invented genomes, the same person gave 1.0, a sibling 0.82, and a parent 0.86.
So a limit of 0.95 also finds a swap within a family, **if the sites are common variants**. With rare ones, everybody seems similar.

If fewer than `min_sites` sites could be compared, the concordance has a reason instead of a value, because somalier reports 0 without any site.

## Files to supply

- **Sites**: a compressed VCF of common, biallelic SNPs with `AF` in INFO, on the same reference and with the same chromosome names as the alignment. somalier
  [publishes such files](https://github.com/brentp/somalier/releases/tag/v0.3.7) for GRCh38.
- **Genotype**: a `Genotype(path, sha256)` from [gwflow-ont-samples](../../types/gwflow-ont-samples/README.md#run-manifest). It is optional. The file is a VCF, compressed or not, with exactly
  one sample and `GT`. Its positions must be sorted and refer to the same reference. It needs no read depths, so
  the result of a SNP array works. It should list homozygous reference genotypes too. Only records with `PASS` or `.` in FILTER count. The
  name of the sample in it does not matter, and is removed.

Without a genotype, `identity_concordance` has the reason "No independent genotype was delivered for this sample."

**The job compares the genotype file with its checksum before it uses it**, because this file decides whether a sample counts as swapped. If it has changed since it was approved, the job fails with a technical error, and there is no verdict. The checksum is the identity of a Logical input. So the same file in another place, or with a new date,
keeps the finished results.

## Privacy

- **Files.** The outputs identify a person, so other users can read none of them.
- **Job log.** The messages of the tools can hold genotypes or the sex of a person. They go to `identity.log` in the work directory of the job, and the job log only says where they are.
- **Arguments.** Every user of a compute node can read them. The name of the genotype file is in none, but **its folder is an argument of Apptainer**.
- **Messages of gwflow.** If the genotype file is missing when gwflow prepares the job, gwflow writes its whole path to a job log. So do not put a sample ID in the
  name of the file or of its folder.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has an invented person, whose reads and genotype agree. Its files were made
with [synthetic_sample.py](../../../tests/synthetic_sample.py). Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-somalier` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-somalier/images/runtime/envs/runtime
```
