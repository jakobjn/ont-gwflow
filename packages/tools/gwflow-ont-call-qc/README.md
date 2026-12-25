# gwflow-ont-call-qc

Counts the calls of one sample in every callset, and compares them with each other. It judges nothing. Python 3.12 and HTSlib 1.25.

`count_calls(calls=SampleCalls(...), karyotype=, fai=, par_regions=, parameters=CountParameters(min_callable_genotype_quality=, min_snvs_for_ratios=), resources=, image=)`
retains

| Output | File | Content |
| --- | --- | --- |
| `metrics` | `metrics.json` | A [QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics) with every metric below |
| `versions` | `versions.json` | The versions of Python and of HTSlib |

[gwflow-ont-gated-calls](../../composites/gwflow-ont-gated-calls) judges the metrics.

## What each metric is

**All counts are of chr1 to chr22**, so they do not depend on the copies of chrX and chrY. Only the last two metrics look at chrX.

| Metric | Callset | Definition |
| --- | --- | --- |
| `snvs`, `small_insertions`, `small_deletions` | DeepVariant, `FILTER` `PASS` | The alternative alleles that the genotype carries |
| `autosomes_without_snvs` | The same | How many of chr1 to chr22 add nothing to `snvs`. The chromosomes come from `fai`, the index of the reference, because a callset does not name a chromosome that it lost. |
| `ti_tv_ratio` | The same | Transitions (A and G, or C and T) divided by all other SNVs |
| `het_hom_ratio` | The same | Sites with two different alleles divided by sites with two copies of one alternative allele. Only SNVs count. |
| `callable_fraction` | The gVCF file of DeepVariant | The bases with a full genotype of at least `min_callable_genotype_quality`, divided by all bases that the file covers. DeepVariant writes nothing for an N in the reference. |
| `longcalld_snvs`, `longcalld_small_insertions`, `longcalld_small_deletions` | The small variants of longcallD, `PASS` | As for DeepVariant |
| `longcalld_autosomes_without_snvs` | The same | As for DeepVariant, from `longcalld_snvs` |
| `mosaic_variants` | The mosaic variants of longcallD | All records |
| `sv_deletions`, `sv_insertions`, `sv_duplications`, `sv_inversions`, `sv_breakends` | The consensus of the callers of structural variants | All records by `SVTYPE`, also those without a genotype. A translocation has up to two records. |
| `cnv_deletions`, `cnv_duplications` | The CNV callset | All records by type |
| `chrx_relative_heterozygosity` | The small variants of longcallD, `PASS` | The share of heterozygous sites among the SNV sites of chrX, divided by the same share on chr1 to chr22. The pseudoautosomal regions are left out. |
| `chrx_difference_from_karyotype` | The same, and the karyotype | How far that value is from the expected one: 0 for one copy of chrX, and 1 for two or more |

### Alleles and genotypes

- A site with two alternative alleles counts each one that the genotype carries. An alternative allele that the genotype does not have counts nowhere.
- `*`, `<*>`, and other symbols count nowhere. The deletion behind a `*` has a record of its own.
- An alternative allele as long as the reference counts as one SNV for each base that differs. A longer one is an insertion, and a shorter one a deletion.
- **If half of a genotype is missing**, as in `./1`, the known allele counts, but the site is neither heterozygous nor homozygous. The same holds for a genotype with one allele, and for a
  site where one of the two alleles is an insertion or a deletion.

### No value rather than a wrong one

A metric without a value has a reason instead. It is never 0 or infinite because of a missing denominator.

| Metric | Not measured if |
| --- | --- |
| Both ratios, and both metrics of chrX | There are fewer than `min_snvs_for_ratios` SNVs, or sites with a genotype, to divide. For the metrics of chrX, both chrX and the other chromosomes need enough of them. Or the denominator is 0. |
| `callable_fraction` | The gVCF file covers no base. |
| `autosomes_without_snvs`, `longcalld_autosomes_without_snvs` | The reference has none of chr1 to chr22. |
| `cnv_deletions`, `cnv_duplications` | No caller judged the read depth of chr1 to chr22. |
| Both metrics of chrX | There is no `par_regions`. |
| `chrx_difference_from_karyotype` | The karyotype is `not_confident`. The heterozygosity itself is still there. |

A count of 0 is a real value. The callset exists, and has no such record.

## Heterozygosity of chrX

**DeepVariant cannot check the karyotype, because it reads it.** For `XY`, it is told that chrX has one copy, and then writes no heterozygous genotype there. longcallD has no option for
the ploidy, so it calls chrX with two copies in everyone. That makes it independent of the karyotype, which comes from the read depth.

The share on chr1 to chr22 is the yardstick. So the ancestry of the person and the depth of the reads change both shares, and mostly cancel.

| | Relative heterozygosity |
| --- | --- |
| 10 women | 0.94 to 1.06 |
| 10 men | 0.10 to 0.26 |

We measured these values in public nanopore callsets of the 1000 Genomes Project, from two women and two men of each of its five groups of populations (doi:10.1101/gr.279273.124). The definition
was the same, except that we also left out the region at 89 to 93 Mb, which resembles chrY. The caller was Clair3, and the genotypes of the men on chrX were diploid. **They were not measured with longcallD.**
The files are those of flow cell R10 in `s3://1000g-ont/PROCESSED_DATA/ALIGNED_TO_HG38/CLAIR3/UNPHASED_VCF`, of the women GM19038, GM19238, GM20847, HG00097, HG00102, HG00513, HG00581, HG01052, HG01061, HG02601, and the men GM19429, HG00109, HG00112, HG00463, HG00533, HG00553, HG00731, HG02334, HG02780, HG03009. The limits in
[gwflow-ont-science-profile](../../types/gwflow-ont-science-profile) use the same files.

| It can show | It cannot show |
| --- | --- |
| That chrX has one copy although the karyotype says two, and the other way round | Two or three copies apart. Both are heterozygous. |
| A swap or a mistake between the reads that gave the depth and those that gave the calls | A swap of the whole sample, because the depth and the calls then fit each other |

- **Two copies of chrX can be alike**, all over or in long stretches: if both came from one parent as copies of one chromosome, or if the parents are related. Then the value is low, and nothing is wrong with the calls.
- Reads of another person add heterozygous sites to a single chrX.
- A person can have cells with one chrX and cells with two.
- Men have a few heterozygous calls outside the pseudoautosomal regions, where chrX resembles chrY or itself.

## Running time

The gVCF file decides it. The job reads it as a stream, so it needs little memory. Python used 13 MB. On a desktop computer, it read 5 million invented records in 5 seconds, and 2 million records of
a VCF file in 3.4 seconds. A gVCF file of a human genome has more than 100 million records, which would take about two minutes at that speed.

## What was tested

The tests run the job on small callsets, whose expected numbers were counted by hand. **It has not run on the callsets of a whole genome.**

## Privacy

The counts describe a person. A low ratio of heterozygous to homozygous variants can show that the parents are related. So other users cannot read the outputs. The messages of a failure go to
`count.log` in the work directory of the job, and not to the job log.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has a few invented variants of a sample with one chrX, and values that fit them in [profile.toml](example/profile.toml). Set
`WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-call-qc` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-call-qc/images/runtime/envs/runtime
```
