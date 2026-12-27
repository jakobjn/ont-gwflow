# gwflow-ont-support-tiers

Marks how well each variant of one sample is supported, adds the copy-number variants of the read depth, and lists every region with a call that needs a closer look.

`support_tiers(calls=MergedCalls(merged=, mosaic=, cnvs=), parameters=TierParameters(...), graph_answers=, resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `backbone.vcf.gz` | Every record of the merged callset, and every copy-number variant. The filter is the tier. |
| `mosaic_vcf`, `mosaic_tbi` | `mosaic.vcf.gz` | The mosaic variants, with `MOSAIC;check` in the filter |
| `unresolved`, `unresolved_tbi` | `unresolved.bed.gz` | One line for each region with calls that do not pass |
| `versions` | `versions.json` | The versions of Python and htslib |

`merged` and `mosaic` are outputs of [gwflow-ont-aardvark](../gwflow-ont-aardvark), and `cnvs` is the JSON document of [gwflow-ont-cnv-merge](../gwflow-ont-cnv-merge).

**It runs twice.** The first run has no `graph_answers`. [gwflow-ont-graph-genotype](../gwflow-ont-graph-genotype) then asks the pangenome graph about the calls that do not pass. The second
run gets its table as `graph_answers`, and can let more calls pass. So the rule for a tier is in this package alone.

## The two tiers

| Filter | Meaning |
| --- | --- |
| `PASS` | At least two independent kinds of evidence, and no conflict, or one that [the graph settles](#what-the-graph-says) |
| `check` | One kind of evidence, or `MERGE` is `conflict` or `not_compared`, and the graph does not settle it. A person must look at it. |

**The kinds of evidence count, and not the callers.** Callers with the same one make the same mistakes.

| `ERROR_MODES` | Whose evidence |
| --- | --- |
| `pileup` | DeepVariant |
| `phased_consensus` | longcallD, for small and for structural variants |
| `read_signatures` | Sniffles2, cuteSV, and SVPG together |
| `read_depth` | The callers of copy-number variants together |
| `graph_genotyping` | The reads near the call, aligned to a pangenome graph |

- That DeepVariant and longcallD are independent is an assumption. Both read the same alignment. `deepvariant_error_mode = "phased_consensus"` takes it back, and then no variant passes that only
  these two have.
- **kanpig decides nothing here.** Its answer is in `KANPIG` and in `GENOTYPES`.
- `PASS` is no statement about the genotype of a structural variant.

## What the read depth says

It is looked up for each deletion and duplication of the consensus. An insertion with `DUPLICATED` is a duplication of these bases. The answer is in `DEPTH`.

| `DEPTH` | Meaning | Evidence |
| --- | --- | --- |
| `changed` | Copy-number variants of the same type are the same event: each has `min_depth_overlap` of its bases in the variant, and together they have that share of the variant. | For it |
| `other_change` | There is a copy-number variant that does not fit, because of its type or its length. | None. Look at it. |
| `no_change` | The depth of the whole variant was judged, the variant is long enough, and there is no change. | It speaks against the variant, but changes no tier. |
| `too_short` | The variant is shorter than `min_depth_visible_length`. | None |
| `not_judged` | A part of it or all of it was not judged. The CNV callset gives the reason. | None |

- The callers name the places that they leave out, such as the centromere, so a variant there is `not_judged`. One caller has to judge the whole variant for `no_change`, so a long variant with a single
  such place in it is `not_judged` too.
- **A copy-number variant is always a record of its own**, also if a structural variant is the same event. Both name the other in `SAME_EVENT`, and have the same evidence. The ends of the
  structural variant are exact, and those of the copy-number variant are the ends of bins.
- An inversion, an insertion of other bases, and a breakend have no `DEPTH`.

## What the graph says

The second run writes it into `GRAPH` of each record that does not pass without it, and the number of copies into `GRAPH_COPIES`.

| `GRAPH` | Meaning | Evidence |
| --- | --- | --- |
| `supports` | The reads have the variant, on as many copies as one of its callers says. If no caller states a number, any will do. | For it |
| `other_copies` | They have it, but on another number of copies. | None. Look at it. |
| `other_allele` | They have it on no copy. | It speaks against the variant, but changes no tier. |
| Any other value | The graph says nothing, for [this reason](../gwflow-ont-graph-genotype#the-answers) | None |

- **A region in conflict passes only if the graph supports one side completely, and nothing of the other.** The numbers of copies must be those of one caller for every call of the region,
  also 0 for a call that it does not have, and those of another caller must differ. Then the calls that are there pass. The others stay in the callset as `check`.
- If the callers have the same numbers and are in conflict all the same, they can disagree about which variants are on one copy. The graph cannot say who is right, so the region stays `check`.
  A region that is `not_compared` passes if the numbers of both callers are those of the graph.
- **No call is ever removed.** A genotype is replaced only in a call that passes because of the graph, and only if it has another number of copies. `GENOTYPE_BEFORE` then has the old one,
  and `GQ` and `PS`, which were about that one, are empty.
- That the graph is independent of the callers is an assumption. The reads are the same. `graph_error_mode = "none"` takes it back: the answers stay in the records, and change nothing.

## The list of unresolved regions

`unresolved.bed.gz` has the columns `contig`, `start`, `end`, `region`, `reason`, `records`, `callers`, `other`, `graph`, and `local_assembly`. The positions count from 0.

- `reason` is `conflict`, `not_compared`, `one_caller` for a small variant that only one caller has, or `one_error_mode` for any other variant.
- `records` has the IDs of all calls of the region that are `check`. Every such call is in exactly one line.
- `other` has the calls of the same event without a record, as `CALLER:CONTIG_POSITION_TYPE_LENGTH`.
- `graph` has the value of `GRAPH` for each of the `records`. It is a dot if the graph was not asked yet.
- **`local_assembly` is always `none`.** No local assembly has looked at any of these regions, because the pipeline has no tool for it. For a structural variant, that means that nobody has put the
  sequence of its ends together from the reads.
- Mosaic variants are not in the list. They are all `check`.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `deepvariant_error_mode` | `pileup`, or `phased_consensus` if DeepVariant and longcallD turn out to make the same mistakes |
| `min_depth_overlap` | The share of bases that a structural variant and its copy-number variants must have in common, seen from both sides |
| `min_depth_visible_length` | A variant of this length or more would show in the read depth |
| `graph_error_mode` | `graph_genotyping`, or `none` if the benchmark shows that the graph repeats the mistakes of the callers |

## What was tested

- The tests compare the tiers of invented callsets with tiers that were worked out by hand. The [example](example) is what the merge wrote for its own example, with two copy-number variants.
  `answers.tsv` is what gwflow-ont-graph-genotype wrote about the calls that do not pass there, with the real vg on an invented graph.
- By hand, once: the merge of one invented chromosome of 155 Mb with 282,000 records took 2 seconds and 150 MB of memory.
- **It has not run on a real genome.** The default resources are estimates.

**The job fails** if a callset has no end marker, and if the result has another number of records than the callsets together. It also fails if the graph's answers are
not about exactly the calls that do not pass without it.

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
