# gwflow-ont-support-tiers

Marks how well each variant of one sample is supported, adds the copy-number variants of the read depth, and lists every region with a call that needs a closer look.

`support_tiers(calls=MergedCalls(merged=, mosaic=, cnvs=), parameters=TierParameters(...), resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `backbone.vcf.gz` | Every record of the merged callset, and every copy-number variant. The filter is the tier. |
| `mosaic_vcf`, `mosaic_tbi` | `mosaic.vcf.gz` | The mosaic variants, with `MOSAIC;check` in the filter |
| `unresolved`, `unresolved_tbi` | `unresolved.bed.gz` | One line for each region with calls that do not pass |
| `versions` | `versions.json` | The versions of Python and htslib |

`merged` and `mosaic` are outputs of [gwflow-ont-aardvark](../gwflow-ont-aardvark), and `cnvs` is the JSON document of [gwflow-ont-cnv-merge](../gwflow-ont-cnv-merge).

## The two tiers

| Filter | Meaning |
| --- | --- |
| `PASS` | At least two independent kinds of evidence, and no conflict |
| `check` | One kind of evidence, or `MERGE` is `conflict` or `not_compared`. A person must look at it. |

**The kinds of evidence count, and not the callers.** Callers with the same one make the same mistakes.

| `ERROR_MODES` | Whose evidence |
| --- | --- |
| `pileup` | DeepVariant |
| `phased_consensus` | longcallD, for small and for structural variants |
| `read_signatures` | Sniffles2, cuteSV, and SVPG together |
| `read_depth` | The callers of copy-number variants together |

- That DeepVariant and longcallD are independent is an assumption. Both read the same alignment. `deepvariant_error_mode = "phased_consensus"` takes it back, and then no variant passes that only
  these two have.
- **kanpig decides nothing here.** Its answer is in `KANPIG` and in the genotype.
- `PASS` is no statement about the genotype of a structural variant.

## What the read depth says

It is looked up for each deletion and duplication of the consensus. The answer is in `DEPTH`.

| `DEPTH` | Meaning | Evidence |
| --- | --- | --- |
| `changed` | Copy-number variants of the same type are the same event: each has `min_depth_overlap` of its bases in the variant, and together they have that share of the variant. | For it |
| `other_change` | There is a copy-number variant that does not fit, because of its type or its length. | None. Look at it. |
| `no_change` | The depth of the whole variant was judged, the variant is long enough, and there is no change. | It speaks against the variant, but changes no tier. |
| `too_short` | The variant is shorter than `min_depth_visible_length`. | None |
| `not_judged` | A part of it or all of it was not judged. The CNV callset gives the reason. | None |

- The callers judge whole chromosomes. A chromosome that was judged can have parts without reads, such as the centromere, and `no_change` means little there.
- **A copy-number variant is always a record of its own**, also if a structural variant is the same event. Both name the other in `SAME_EVENT`, and have the same evidence. The ends of the
  structural variant are exact, and those of the copy-number variant are the ends of bins.
- An inversion, an insertion, and a breakend have no `DEPTH`.

## The list for the conflict resolution

`unresolved.bed.gz` has the columns `contig`, `start`, `end`, `region`, `reason`, `records`, `callers`, and `other`. The positions count from 0.

- `reason` is `conflict`, `not_compared`, `one_caller` for a small variant that only one caller has, or `one_error_mode` for any other variant.
- `records` has the IDs of all calls of the region that are `check`. Every such call is in exactly one line.
- `other` has the calls of the same event without a record, as `CALLER:CONTIG_POSITION_TYPE_LENGTH`.
- Mosaic variants are not in the list. They are all `check`.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `deepvariant_error_mode` | `pileup`, or `phased_consensus` if DeepVariant and longcallD turn out to make the same mistakes |
| `min_depth_overlap` | The share of bases that a structural variant and its copy-number variants must have in common, seen from both sides |
| `min_depth_visible_length` | A variant of this length or more would show in the read depth |

## What was tested

- The tests compare the tiers of invented callsets with tiers that were worked out by hand. The [example](example) is what the merge wrote for its own example, with two copy-number variants.
- By hand, once: the merge of one invented chromosome of 155 Mb with 282,000 records took 2 seconds and 150 MB of memory.
- **It has not run on a real genome.** The default resources are estimates.

**The job fails** if a callset has no end marker, and if the result has another number of records than the callsets together.

## Privacy

Error messages can hold a variant. They go to `tiers.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py).

## Test a checkout

Run `./dev check gwflow-ont-support-tiers` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-support-tiers/images/runtime/envs/runtime
```
