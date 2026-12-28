# gwflow-ont-aardvark

Merges the small variants of DeepVariant and longcallD, and carries the structural variants of the consensus along. Aardvark 1.3.0 decides whether both callers describe the same
sequence. The callset says who has each variant, and a table says what became of every input record.

`merge_callsets(callsets=Callsets(deepvariant=, longcalld=, longcalld_sv=, longcalld_mosaic=, consensus=, raw_calls=), reference=Reference(fasta=, fai=, tandem_repeats=, par_regions=), karyotype=, parameters=MergeParameters(...), resources=, image=)`
retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `merged.vcf.gz` | The small variants, with one record for each allele, and the structural variants |
| `mosaic_vcf`, `mosaic_tbi` | `mosaic.vcf.gz` | longcallD's mosaic variants as it wrote them, with an ID and the fields `CALLERS` and `MERGE` |
| `calls` | `calls.tsv.gz` | One row for each alternative allele of each input record, with what became of it |
| `versions` | `versions.json` | The versions of Aardvark and htslib |

`longcalld`, `longcalld_sv`, and `longcalld_mosaic` are the three callsets of [gwflow-ont-longcalld](../gwflow-ont-longcalld). `consensus` and `raw_calls` are the outputs of
[gwflow-ont-sv-consensus](../gwflow-ont-sv-consensus). Any callset can have no records. This Task does not judge how well a call is
supported. [gwflow-ont-support-tiers](../gwflow-ont-support-tiers) does.

## What the comparison says

| `MERGE` | Meaning |
| --- | --- |
| `agree` | Both small-variant callers give the same sequence on the same number of copies. Or a structural variant is also in a callset of small variants, with the same sequence. |
| `one_caller` | Only one of the two has a call within 50 bases. |
| `conflict` | Both have calls there, and they differ. **This holds for every call of the region, also for one that both have.** |
| `not_compared` | Aardvark gave no answer. Nothing is known about the region. |
| `one_callset` | A structural variant that no small variant resembles |
| `bypassed` | A structural variant that was not compared, because it is symbolic, a breakend, or as long as `max_compared_length` |
| `mosaic` | A mosaic variant of longcallD |

| Field | Content |
| --- | --- |
| `CALLERS` | Who has this variant. In a region with `agree`, a caller can have written it in another way. |
| `GENOTYPES` | What each caller says itself, such as `longcalld:1\|0,deepvariant:0/0:RefCall`. The last part is there if the caller has the allele, but did not call it. |
| `REGION`, `STRATUM` | The calls that were compared together, and where they are: `tandem_repeats` or `elsewhere` |
| `OTHER_COPY` | The records that a caller has together with this one in a single genotype, such as `1/2`. So the two are on different copies, also without a phase. It is not there on a chromosome with one copy, and not if the comparison wrote one of the two alleles in another way. |
| `OTHER` | Calls of the same event that have no record of their own, as `CALLER:CONTIG_POSITION_TYPE_LENGTH` |

- **In a region with a conflict, two records can be one event**, such as a deletion of 20 bases for one caller and 22 for the other. They have the same `REGION`.
- Each allele is trimmed and moved to the left, as `bcftools norm` does. The table has the caller's own position.
- For small variants, `QUAL`, `GQ`, `DP`, and `AD` are those of the first caller in `GENOTYPES`. The genotype has no phase. `./1` means that the other copy has another alternative allele, or that the caller
  did not state it.
- **A structural variant has the genotype of kanpig if that has a copy of the variant.** If not, it has the genotype of longcallD, or else that of the caller of small variants with the same event, and all
  other sample fields are empty. So a variant that one of them can genotype can be reported. `GENOTYPES` has the answers of all of them, and kanpig's comes first.
- In each stratum, one caller leads. Its records describe the variants that both have. Who leads changes no value of `MERGE`.

## One event as a small and a structural variant

An event of about 50 bases can be 49 bases long for one caller and 52 for another. A structural variant shorter than `max_compared_length` is compared with every small insertion or
deletion within `max_distance`, and with several in a row.

| Small calls | Result |
| --- | --- |
| The same sequence, and the genotypes fit | One record, the structural variant, with `agree`. The caller is added to `CALLERS`. |
| The same sequence, but another number of copies, or several calls that can be on different copies | One record, the structural variant, with `conflict` |
| At least `min_sequence_similarity` of the changed bases are the same | One record with `conflict`. The other calls are in `OTHER`. It is the structural variant, or the small variant if both small-variant callers have the same allele. |
| Less | Two records |

The similarity is the smaller one of the two `BASEPAIR` values, recall and precision, of `aardvark compare`. **Insertions with nothing in common reach up to 0.76**, in 1040 pairs of random
sequences of 30 to 1000 bases, because every fourth base agrees by chance and gaps help. So a limit below 0.8 joins different insertions.

longcallD's own small variants are never compared with a structural variant that longcallD supports. They are its other allele.

## Copies of chrX and chrY

If `sex_chromosomes` in the karyotype document is `XY`, a call outside the regions in `par_regions` counts as homozygous for both callers. DeepVariant can only write `1/1` there, and longcallD can
write `0/1`. A genotype is `1` if the caller has the allele on every copy. With any other karyotype, also `not_confident`, nothing is assumed, and the genotypes are compared as they are.

If DeepVariant has the allele but did not call it (`RefCall` or `NoCall`), longcallD's variant is `one_caller`, and `GENOTYPES` says what DeepVariant wrote.

## No call is lost

Every alternative allele has one row in `calls.tsv.gz`, with one of these in the column `status`. The column `record` has the IDs of the records that stand for it.

| Status | Meaning |
| --- | --- |
| `kept` | It has its own record. |
| `same_allele` | The record of the other caller has the same allele. |
| `same_sequence` | The records of the other caller give the same sequence in another form. |
| `same_event` | It is a small variant that a structural variant stands for, or the reverse. |
| `mosaic` | It is in `mosaic.vcf.gz`. |
| `structural_variant` | A long allele of longcallD. The table of the consensus says what became of it. |
| `not_a_call` | Its caller did not call it, or the genotype does not have this allele. |
| `spanning_deletion` | The allele `*`, which stands for a deletion of another record |

The short alleles that the consensus calls `too_short` are merged with the small variants, because no small callset has them.

**The job fails if the numbers do not add up:** if the records read are not as many as the lines of each file, if a call has no status, if Aardvark did not load every call that it was given, or if the
callset has another number of records than the table. It also fails if a mosaic variant is in another callset than `longcalld_mosaic`, or a germline variant is in that one.

## Aardvark 1.3.0

We compare each contig and stratum with `aardvark merge --merge-strategy no_conflict`. We use only its verdict on each region, and take the records from the callers. This is what the program did.

| Behavior | What this package does |
| --- | --- |
| It leaves out a variant that is not inside one region of `--regions`, without a message. | Calls less than `min_variant_gap` bases apart always share one region. The region covers all of them, and has one stratum. |
| A region with a conflict is only in `failed_regions.bed.gz`. No call of it is in the merged callset. | All calls stay. |
| The merged callset has only `GT` and `RI`. | The records come from the callers. |
| It gives up on a region after 300 seconds. Then the region is in none of its files, and the exit status is still 0. We read this in the source code, and did not see it happen. | Such a region is `not_compared`. |
| `.\|1` is compared as `0/1`. | The same |
| Two calls that exclude each other, such as a change inside a deletion on both copies, are `different`, even if both callsets are equal. | They are a `conflict`. |
| A reference in lower case gives the same answers. | The bases are written in upper case anyway. |

GRCh38 leaves a few bases open, such as `B` for C, G, or T at chr3:16,902,883. longcallD writes `N` for such a base, and other callers can copy the letter. The merge treats all of them as `N`,
and writes `N` in the record of a small variant.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `tandem_repeats_lead`, `elsewhere_lead` | The caller whose records describe the variants of a stratum |
| `min_variant_gap` | `--min-variant-gap`. A call this many bases after the end of all before it starts a new region. |
| `max_compared_length` | A structural variant of this length or more is not compared. |
| `max_distance` | How far apart a small and a structural variant can start and still be one event |
| `min_sequence_similarity` | The share of changed bases that both must have to be one event |

## What was tested

- The tests run the real Aardvark on invented callsets. The expected results were worked out by hand. Only the region without an answer uses a stand-in for the output of Aardvark.
- By hand, once: one invented chromosome of 155 Mb with about 258,000 variants of each caller, and 95,000 records that DeepVariant did not call. With one core, it took 20 seconds and 1.3 GB of memory.
- **It has not run on a real genome.** Real calls lie closer together in repeats, and a region can take up to five minutes there. The default resources leave room for that, but they are estimates.
- Small variants are not compared with a structural variant that they lie in, such as a change inside a deletion.

## Privacy

The messages of Aardvark can name variants. They go to `merge.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has invented callsets, which
[tests/small_callsets.py](../../../tests/small_callsets.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-aardvark` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-aardvark/images/runtime/envs/runtime
```
