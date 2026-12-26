# gwflow-ont-score-small

Scores the small variants of a callset against a truth set, for each stratum. hap.py 0.3.15 with vcfeval of rtg-tools 3.12.1, vcfdist 2.6.4, bcftools 1.23.

| Task | What it retains |
| --- | --- |
| `prepared_callset(callset=, role="truth" or "calls", ...)` | The small variants in a form that both scorers read in the same way, and the count of every change |
| `happy_scores(scored=, ...)` | Scores of variants with their genotypes, from hap.py |
| `vcfdist_scores(scored=, ...)` | Scores of the two haplotypes, from vcfdist |
| `phase_errors(scored=, ...)` | The places where the phase is wrong, from vcfdist |

`happy_scores` and `vcfdist_scores` retain the same files:

| Output | File | Content |
| --- | --- | --- |
| `scores` | `scores.json` | [Counts, recall, and precision](../../types/gwflow-ont-scores/README.md#scores) for each stratum and type |
| `annotated_vcf`, `annotated_tbi` | `annotated.vcf.gz` | Every variant of the truth and of the calls, with its result in `BD` (`TP`, `FP`, `FN`, or `UNK`), and its strata in `Regions` |
| `counts` | `counts.csv` | All counts of hap.py, also by genotype and length. **Its ratios are 0 where there is nothing to score**, so do not use them. |
| `versions` | `versions.json` | |

`happy_scores` also retains `errors` (`errors.tsv.gz`), a [table of events](../../types/gwflow-ont-scores/README.md#the-table-of-events) with only the missed variants and the false calls.
[gwflow-ont-error-overlap](../gwflow-ont-error-overlap) compares two of them.

## Is the phase right?

`vcfdist_scores` cannot say this, because it sees the phase only within a group of close variants. `phase_errors` follows each phase block from one group to the next, and
counts where the calls change to the other haplotype of the truth. Only variants with a phase in the truth and in the calls take part.

| In `phase.json` | Meaning |
| --- | --- |
| `compared` | The `groups` of close variants that show a haplotype, the `blocks` that they are in, and the pairs of `neighbors` in the same block |
| `errors` | `switches`, which last until the next error, and `flips`, where a single group is on the wrong side. A flip is wrong for the neighbor on each side, so it adds two to `wrong_neighbors`. |
| `error_rate` | `wrong_neighbors` / `neighbors`. It has no value if there are no neighbors. |

`errors.tsv` has the place between each two wrong neighbors, as in a BED file. A block whose haplotypes are both swapped has no error, because the numbers of the haplotypes mean nothing.

- **A short block has few errors.** So compare the rate together with the length of the blocks, and with the share of the variants that have a phase.
- It judges only small variants, so it says nothing about the phase of a structural variant.
- Where the truth starts a new phase block, a pair of neighbors is not compared.

## Which scorer to use

- **hap.py** ignores the phase, and compares variants. Use it for a callset without phases, such as that of DeepVariant.
- **vcfdist** compares haplotypes, so close variants on the wrong copies are errors. It counts alleles: a homozygous variant counts twice.
- By itself, vcfdist silently leaves out every heterozygous variant without a phase, so the Task gives these an arbitrary one. vcfdist can swap the two copies of a group of close variants, so
  this only matters where a group has several of them. `phase_dependent_fn` and `phase_dependent_fp` count the errors in such groups.

## How each case is treated

| Case | Treatment |
| --- | --- |
| A record of the calls whose FILTER is not `PASS`, such as `RefCall` | Left out. In the truth, `.` also passes. `filters` changes this, for example for a merged callset with a tier in FILTER. |
| A base of GRCh38 that is open, such as the `B` at chr3:16,902,883 | It becomes `N` in the truth, in the calls, and in the genome that the scorers read. longcallD writes `N` there. Otherwise the scorers lose variants next to it without a word. |
| A genotype without an alternative allele | Left out |
| Half of a genotype is missing: `./1`, `.\|1` | The missing half counts as the reference. |
| Two alternative alleles in two records with `./1`, as [gwflow-ont-aardvark](../gwflow-ont-aardvark) writes them | They match one record of the truth with both. |
| A haploid genotype on chrX or chrY: `1` | Counts as `1\|1`. So `1` and `1/1` are the same, and `0/1` is a wrong genotype. |
| The allele `*` | The reference on that copy. The record of the deletion says the rest. |
| A symbolic allele such as `<DEL>` | The record is left out. |
| The length changes by `min_sv_length` or more | Left out of the truth and of the calls. As in [gwflow-ont-longcalld](../gwflow-ont-longcalld), the longest allele of a record decides. |
| A call outside the confident regions | Never an error. hap.py counts it as `outside_confident`; vcfdist does not count it. |
| A true variant outside the confident regions | Not counted |
| A deletion that crosses the edge of a confident region | hap.py scores it. vcfdist leaves it out. |
| An insertion at the edge | hap.py scores it only if the bases on both sides are confident. |
| A wrong genotype | hap.py: a missed variant, a false call, and one `wrong_genotype`. vcfdist: only the allele that differs. |
| Several substitutions side by side, written as one record in the truth and as several in the calls | They match, but hap.py counts the truth as `INDEL` and the calls as `SNP`. |

A variant is in a stratum if its bases are in a region of it. Coordinates of BED files start at 0, so the region `4000 5000` holds the positions 4001 to 5000.

## Parameters

`SizeLimit(min_sv_length=)` has no default, because the truth and all callsets must be split at the length that the callers use. The other options are fixed, and stated in
[task.py](src/gwflow_ont_score_small/task.py). `--phasing-threshold 0.001` differs from the default of vcfdist (0.6), which would keep an arbitrary phase although the other one fits better.

## What was tested

- The tests run both real scorers on 28 constructed cases, and compare every count with values that were worked out by hand. See [test_scores.py](tests/integration/test_scores.py).
- They also run on callsets without records and without a phase, and find a known switch and flip, with variants without a phase in between.
- By hand, once: hap.py scored chr21 of a public Nanopore callset of HG002 against GIAB v5.0q in 20 seconds, and the table of errors had exactly the errors that hap.py counted.
- **It has not run on a whole genome.** The default resources are estimates.

## Licenses

| Tool | License |
| --- | --- |
| hap.py | BSD-2-Clause. It needs Python 2.7, which has had no fixes since 2020, so it has its own environment in the image. |
| rtg-tools | BSD-2-Clause. As packaged, it sends the log of a crash to its makers. The image turns that off. |
| vcfdist | GPL-3.0 |

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has an invented genome and callsets, which [make_callsets.py](example/make_callsets.py) wrote. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-score-small` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit the `environment.yml` of [one of the two environments](images/runtime/envs), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-score-small/images/runtime/envs/happy
```
