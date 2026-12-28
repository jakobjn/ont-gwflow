# gwflow-ont-graph-genotype

Asks a pangenome graph about the calls of a sample that do not pass. `vg` aligns the reads near these calls to the graph, and `vg call` genotypes it there. This is a second look at the same
reads. It is no assembly.

| Task | Retains |
| --- | --- |
| `split_graph(gbz=, fai=, resources=, image=)` | `graph.chr1.gbz` through `graph.chr22.gbz`, `graph.chrX.gbz`, `graph.chrY.gbz`, and `versions` |
| `choose_windows(calls=OpenCalls(callset=, unresolved=), reference=GenotypeReference(...), parameters=WindowParameters(...), resources=, image=)` | `windows` (`windows.tsv`), `metrics`, and `versions` |
| `graph_genotypes(windows=, callset=, alignment=AlignedSample(...), karyotype=, reference=GenotypeReference(...), graph=PangenomeIndex(...), parameters=GenotypeParameters(...), resources=, image=)` | `answers` (`answers.tsv`), `metrics`, and `versions` |

- `callset` and `unresolved` are outputs of [gwflow-ont-support-tiers](../gwflow-ont-support-tiers), and `karyotype` is one of [gwflow-ont-karyotype](../gwflow-ont-karyotype).
- The indexes of the graph are outputs of `giraffe_index` in [gwflow-ont-vg-giraffe](../gwflow-ont-vg-giraffe).
- **This package changes no call and no tier.** `support_tiers` reads `answers.tsv`, and has the rule for what an answer means.

## Which calls are examined

One Task chooses for the whole sample, so `max_regions` holds for all chromosomes together. A region is a line of the list of unresolved regions.

1. Regions with a `conflict`
2. `not_compared`
3. `one_error_mode`, which are mostly structural variants
4. `one_caller`, which are the small variants of one caller

Within a reason, a checksum of the place decides. So no chromosome comes first, and a new run chooses the same.

`windows.tsv` has a line for each call. Its `status` is `examine`, or the reason why the graph is not asked.

| `status` | Reason |
| --- | --- |
| `above_cap` | There were too many regions. |
| `homopolymer` | The call only changes the length of a run of one base, of `min_homopolymer_length` or more. The reads have the same mistakes there, whatever they are aligned to. |
| `too_long` | An allele has more than `max_allele_length` bases. Too few reads cross it. |
| `no_sequence` | The record has no bases, as for an inversion, a duplication, a breakend, or a copy-number variant. |
| `similar_call` | Another caller has a similar call, and the merge gives no bases of it. So nobody can say which of both the graph supports. |
| `incomplete_region` | Another call of the same conflict cannot be examined. |
| `other_contig` | It is not on chr1 to chr22, chrX, or chrY. |

Only regions that can be examined count for the cap. `metrics` has `second_look_regions`, `second_look_regions_above_cap`, and `second_look_regions_not_examinable`.

## The answers

`answers.tsv` has a line for each call in `windows.tsv`. A call that was not examined keeps its status from there.

| `status` | Meaning |
| --- | --- |
| `judged` | The graph has the allele, and the reads say on how many copies the sample has it: `copies` is 0, 1, or 2, of the `ploidy` copies that it has of the place. `quality` is `GQ` of `vg call`. |
| `not_in_graph` | The graph does not have the allele. It says nothing about the call. |
| `poor_fit` | The reads differ from every path of the graph in the same way. The sample has an allele there that the graph lacks. |
| `unclear` | There are fewer than `min_reads` reads, the quality is below `min_genotype_quality`, `vg call` and the reads do not say the same, or another variant reaches into the place. |
| `too_many_reads` | More than `max_window_reads` reads are near the call, as in a repeat that the reference has fewer times. |
| `no_graph` | The graph has no such chromosome. `metrics` counts these calls in `second_look_calls_without_graph`. |

## Why `vg call` alone is not enough

We tried `vg call` 1.79.0 on small invented graphs.

| Case | What `vg call` writes |
| --- | --- |
| The graph has the allele, and the reads support it | The right genotype, and `PASS` |
| The reads have an allele that the graph lacks | **`PASS`, and the genotype of the nearest allele.** For a change of one base, that is the reference. For a new insertion of 280 bases, it is two copies of a known one with 300. |
| Another base at a place where the graph has a variant | No reads, a genotype with two copies, and the filter `lowad`. So a genotype without `PASS` means nothing. |
| Fewer than 4 reads | A genotype with a filter. With 4 reads, it is `PASS` with a quality of 7. |
| A run of one base that a third of the reads have too short | `PASS`, with one copy of the shorter run and a quality of 168. The graph repeats the mistake of the reads. |
| A variant inside another one | Nothing without `--all-snarls`. With it, copies among only those reads that have the place at all |

So each call gets three checks more.

1. **Does the graph have it?** We align the reference near the call, with the call in it. If the graph has the allele, the path has exactly its bases. A structural variant can differ in some
   of them (`min_sequence_similarity`), and a small variant cannot.
2. **Do the reads say the same?** We count the reads whose path crosses the whole place, and those of them with the allele. Their share must fit the copies of `vg call`.
3. **Do the reads fit their paths?** Reads with an allele that the graph lacks all have the same difference from their path. If a quarter of them or more do, the answer is `poor_fit`.

A shorter or longer run of one base is no difference here.

## The jobs

The [reference pipeline](../../pipelines/gwflow-ont-reference#add-a-pangenome-graph) runs `split_graph` once for the bundle.
The GRCh38 paths in each file from `vg chunk` identify its chromosome. `PangenomeIndex.parts` maps chromosome names to these files.
All samples of that release share the parts. The example builds its own parts.

After `choose_windows`, each sample has these jobs.

| Job | What it does |
| --- | --- |
| `map` | Loads the graph once, and aligns all reads near the chosen calls, with their whole length |
| `genotype_CHROMOSOME` | Runs `vg pack` and `vg call` on one chromosome, and compares |
| `gather` | Joins the tables |

There is one `genotype` job for each of chr1 to chr22, chrX, and chrY that the FASTA index has. Each one always writes its table, also without a call to examine. So the plan never depends on the calls.

`no_graph` never hides a failure. The `split` job marks each chromosome missing from the FASTA or the graph. It stops the reference build if

- the graph has none of the chromosomes,
- the graph has a chromosome in several parts, or two chromosomes in one part, or
- `vg chunk` leaves out a chromosome that the graph has.

With exactly `XY` in the karyotype, chrX and chrY have one copy outside the pseudoautosomal regions. Any other sample has two.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Record | Parameter | Meaning |
| --- | --- | --- |
| `WindowParameters` | `max_regions` | The most regions that are examined in a sample. 0 turns the second look off. |
| | `max_allele_length` | The longest allele that is examined, in bases |
| both | `min_homopolymer_length` | A run of one base from this length on is a homopolymer |
| `GenotypeParameters` | `min_genotype_quality` | The lowest `GQ` of `vg call` that counts |
| | `min_reads` | The fewest reads that must cross the place |
| | `max_window_reads` | The most reads near one call |
| | `min_sequence_similarity` | How similar two alleles of a structural variant must be to be the same one, from 0 to 1 |

## What was tested

- [test_graph.py](tests/integration/test_graph.py) runs all jobs with vg 1.79.0 on an invented sample, whose variants are known. The [example](example) has the callset of
  [gwflow-ont-support-tiers](../gwflow-ont-support-tiers)' own example.
- By hand, once: the `split` job on the real chrM, chrEBV, and unplaced contigs of the graph `hprc-v2.1-mc-grch38`, which have 171 contigs of GRCh38 in 160 parts. In 6 of these, the file name has
  only one of several contigs, which is why the job reads the paths. The HPRC builds each chromosome as a graph of its own, and
  [does not clip GRCh38](https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/README), so we expect one part for each.
- By hand, once: three invented chromosomes of 1 Mb, each with a variant every 80 bases, a graph of 24 haplotypes, and a sample that is not one of them. Of 22,747 answers
  with a number of copies, one was wrong. It had a second copy of a variant that is opposite a long deletion. No call was confirmed that the sample does not have. Of the calls that the sample
  and the graph both have, 77% got such an answer.
- **It has not run on the whole graph of the Human Pangenome Reference Consortium (HPRC), or on real reads.** That graph needs more memory than our computer has. The default resources are estimates.
- An invented graph has no large repeats, no centromeres, and no wrong haplotypes.

## Limits

- **A variant opposite a long deletion can look as if it were on two copies**, because no read of the other copy is near it. DeepVariant and longcallD write such a genotype too.
- The reads are the same as those of the callers. If the reads themselves are wrong, the graph is too.
- **To measure this package, use a graph without the sample.** The public benchmark samples are in the pangenome, which would then know all their variants.
- `vg call --read-likelihood` is not used. The release notes of vg 1.79.0 call that part "AI-generated".

## Privacy

The command lines name no sample. Error messages can hold a variant, so they go to a log file in the work directory of the job. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py).

## Test a checkout

Run `./dev check gwflow-ont-graph-genotype` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-graph-genotype/images/runtime/envs/runtime
```
