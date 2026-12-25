# gwflow-ont-error-overlap

Counts the errors that each two callsets of a benchmark genome have in common, so a person can see whether two callers are independent. It is our own program.

The [tiers](../gwflow-ont-support-tiers) pass a variant if two callers with different error modes have it. That is only right if such callers rarely make the same mistake.

`error_overlap(tables=[ErrorTable(callset, error_mode, events, scores), ...], parameters=SharingParameters(max_distance=), resources=, image=)` compares every pair of the tables and retains

| Output | File | Content |
| --- | --- | --- |
| `overlap` | `overlap.json` | The numbers of each pair, for each stratum and type. The [schema](../../types/gwflow-ont-scores/src/gwflow_ont_scores/error-overlap.schema.json) explains them. |
| `table` | `overlap.tsv` | The same numbers in one table for a person |
| `versions` | `versions.json` | |

`scores` and `events` are outputs of [gwflow-ont-score-svs](../gwflow-ont-score-svs). For small variants, they are `scores` and `errors` of `happy_scores` of [gwflow-ont-score-small](../gwflow-ont-score-small).
**All tables of a Task must come from the same scorer and truth**, or the job fails.

## How to read it

`tiers_assume` says what the tiers take for granted: `independent` if the error modes differ, and `shared` if they do not. The program gives no verdict.

| Column | For independent callers | For callers that share their errors |
| --- | --- | --- |
| `missed_ratio`: the variants that both miss, divided by how many that would be by chance | About 1 | Far above 1 |
| `false_first_shared`, `false_second_shared`: false calls that the other callset has too | Almost none | Many |
| `false_first_near`, `false_second_near`: the same, but any false call close by is enough | Few | Many |
| `false_if_both`: the share of false events among those that both callsets have | Far below the share of false calls of each one | About the same as that of each one |

- **`false_if_both` is the most important number.** It is how often a variant is wrong that passes only because of these two callers.
- **Compare within a stratum.** Repeats cause errors in all callers, so also independent callers have a `missed_ratio` above 1 for all regions together.
- With few errors, the ratio is mostly chance. Read the counts beside it.
- All callsets come from the same reads and the same alignment. An error of those is an error of every caller.

## When two errors are the same

| Error | Rule |
| --- | --- |
| A missed variant | It is the same variant of the truth. |
| A false small variant | At least one alternative allele is the same, at the same place. |
| A false structural variant | The type is the same, the shorter length is at least `min_similarity` of the longer one, and either the starts are at most `max_distance` apart, or they have that share of their bases in common. |

For small variants, hap.py counts a wrong genotype as a missed variant and as a false call. For structural variants, the genotype does not matter here.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `max_distance` | none | False calls with at most this distance are near each other. |
| `min_similarity` | 0.5 | See above. A low value hides no shared error. |

## What was tested

- The [tests](tests/integration/test_overlap.py) compare invented tables with numbers that were worked out by hand.
- By hand, once, with two callsets of chr21 of HG002 that hap.py had scored against GIAB v5.0q: the shared errors were those that the two tables have in common, and it took less than a second. The variants of the
  truth had the same IDs in both tables.
- **It has not run on a whole genome.** The default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) compares invented tables, which [make_tables.py](example/make_tables.py) wrote. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-error-overlap` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-error-overlap/images/runtime/envs/runtime
```
