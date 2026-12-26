# gwflow-ont-arm-comparison

Compares the scores of alignment arms, and says what the adoption rule means for each. It is our own program. The result is a table for a person. **Nothing here changes the arm of production.**

The rule: an arm replaces the arm of production only if it is **non-inferior in every comparison that decides, and better in at least one**. Its cost is beside it.

`arm_comparison(scores=[ArmScores(genome, arm, stage, scorer, scores, places), ...], fai=, production_arm=, criteria=, parameters=, cpu_hours=, limitations=, resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `report` | `comparison.html` | The page for a person: what the rule says about each arm, every difference with its interval, and the CPU hours |
| `comparison` | `comparison.json` | The same, for a program |
| `versions` | `versions.json` | |

`scores` and `places` are outputs of the same Task: `scores` and `annotated_vcf` of [gwflow-ont-score-small](../gwflow-ont-score-small), or `scores` and `events` of
[gwflow-ont-score-svs](../gwflow-ont-score-svs). [gwflow-ont-benchmark](../../pipelines/gwflow-ont-benchmark#compare-the-arms) finds them for you.

## What the laboratory must decide

`Criteria.load` reads [criteria.json](example/criteria.json), whose [schema](src/gwflow_ont_arm_comparison/criteria.schema.json) explains every field. **Nothing in it has a default, and the
margins of the example are invented.** Fix them before anybody sees a score.

- **A margin** is how much worse an arm may be and still count as non-inferior. `0.001` is 0.1 percentage points. Each row of the scores needs one for the recall and one for the precision.
- **`null` instead of a margin** says that this row does not decide. The page lists all such rows, because "non-inferior everywhere" says nothing about them. A row that the criteria forget stops the job.
- **`seed`** is fixed here too, so nobody can try several.

### How many rows should decide

Every row makes the rule harder to meet, and also makes it easier to be better somewhere by luck. For independent rows of two arms that are equal:

| Rows that decide | Non-inferior in all, if each shows it with a probability of 90% | Better in at least one, by luck |
| --- | --- | --- |
| 1 | 90% | 2.5% |
| 5 | 59% | 12% |
| 20 | 12% | 40% |
| 100 | 0.003% | 92% |

So a good arm mostly fails if many small strata decide, and "better in at least one" alone says little. The page has these chances for the real data, whose rows are not independent. It also says which
differences are still better if all rows count together. **Choose few rows, each large enough for its margin, and set the others to `null`.**

## How to read the result

| Result | The 95% interval of the difference |
| --- | --- |
| Better | All of it is above 0. |
| Non-inferior | All of it is above minus the margin. |
| Worse | All of it is below minus the margin. |
| **Not shown to be non-inferior** | It holds minus the margin. **This does not mean that the arm is worse.** There is too little data to tell. |
| Too few places to tell | Fewer than 50 windows have a variant. Nobody can judge such a row, so give it `null`. |

The page never writes "worse" for an arm that is only not shown to be non-inferior.

## How the intervals are made

- **In pairs.** All arms have the same reads and the same truth, so only the variants that one arm alone finds matter. That makes the interval much narrower than one for two independent samples.
- **Windows of 100,000 bases.** Errors come in groups, because one read that is in the wrong place spoils all variants on it. The bootstrap draws whole windows, 10,000 times. The same windows are drawn for all arms,
  genomes, strata, and scores. A window is longer than almost every read, and the MHC, with about 5 Mb, still has about 50 of them.
  A variant counts where it starts.
- **A check with windows that are ten times as long.** The page shows how much larger the standard error is then. Far above 1 means that errors reach further than a window, so the interval is too narrow.
  With few windows, this number varies much by chance.
- **Four extra windows.** If two arms never differ, a plain bootstrap gives an interval without any width, even for 10 variants. So two windows are added where only the first arm is right, and two where only the
  second is. For 60 variants without a difference, the interval is then ±6 percentage points, as the exact limit for 0 of 60 says.
- **Genomes are added up**, on all genomes that have both arms. The column "By genome" shows each alone.

The program reads every variant again and counts it by window. If the counts are not those of the document of scores, the job fails.

`BootstrapParameters(block_length=100_000, replicates=10_000, min_windows=50)` are its parameters.

## CPU hours

`CpuHours.load([paths])` reads files that `gwflow-ont-benchmark cpu-hours` wrote, because only Slurm knows what a job cost. [What they count](../../pipelines/gwflow-ont-benchmark#cpu-hours). Without them, the page says that
they were not measured. The comparison fails if they lack an arm or a genome.

## What it cannot show

- **How the difference varies between people.** The bootstrap draws regions, not genomes. There are at most six genomes, and HG005, HG006, and HG007 are one family, as HG002 and HG004 are.
- **HG003 is refused.** It is the test genome, so it must not take part in the choice of an arm.
- What is outside the confident regions of the truth.
- **The phase.** It reads only documents with a recall and a precision, so not those of `phase_errors`.

## What was tested

- [test_intervals.py](tests/integration/test_intervals.py) checks the intervals against known answers: the formula for pairs (McNemar), groups of variants that are lost together, and the exact limit for few variants.
  Of 300 invented data sets with a known difference, 96% of the intervals held it. If each variant is drawn alone, only 76% do.
- It also checks the chances of the table above with 20 independent data sets.
- [test_comparison.py](tests/integration/test_comparison.py) applies the rule to invented arms with numbers that were worked out by hand, and checks that the same seed gives the same files.
- By hand, once, with two invented files of 4.5 million variants: 46 seconds and 0.4 GB. So six genomes in three arms should take about 15 minutes for each scorer.
- The test of the campaign in [gwflow-ont-benchmark](../../pipelines/gwflow-ont-benchmark) gives it real results of hap.py and vcfdist. By hand, once, it also read real results of Truvari and of the overlap scorer.
- **It has not compared real arms.** The numbers of the example are invented.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) compares invented scores, which [make_scores.py](example/make_scores.py) wrote. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-arm-comparison` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

The image is the same as that of [gwflow-ont-acceptance](../gwflow-ont-acceptance). Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-arm-comparison/images/runtime/envs/runtime
```
