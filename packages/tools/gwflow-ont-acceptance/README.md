# gwflow-ont-acceptance

Shows for every class of variants whether the evidence supports what the laboratory wants to claim, and adds the acceptance of a release to its manifest. It is our own program.
The bounds come from [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats._result_classes.BinomTestResult.proportion_ci.html).

`acceptance_evaluation(release=Release.load(…), criteria=Criteria.load(…), evidence=Evidence.load(…), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `report` | `evaluation.html` | The page for the director of the laboratory: each class with its claim, the counts, and what is missing |
| `evaluation` | `evaluation.json` | The same for a program |
| `versions` | `versions.json` | |

**The program accepts nothing.** It only says what can be claimed. A person decides, and signs a document of the laboratory.

## Accept a release

1. **Fix the criteria before the validation**, in a file as in the [example](example/criteria.json). [What the laboratory decides](#what-the-laboratory-decides) has the list.
2. Run the validation with exactly the release that will be used, and write down the [evidence](example/evidence.json). `gwflow-ont-acceptance checksum release.json` prints the checksum that it must name.
3. Run the Task, and read `evaluation.html`.
4. If the laboratory accepts the release, add its record to the manifest:

```bash
gwflow-ont-acceptance attach release.json --evaluation results/acceptance/evaluation.json --record ACC-7 --accepted-on 2027-03-01
```

`attach` refuses an evaluation of another release, one in which no class can be claimed, and a manifest that has a record already. Then
[production](../../pipelines/gwflow-ont-production/README.md#when-a-release-counts-as-accepted) reads the record. Its reports lose the mark "Not validated for clinical use", but keep it for each class that
cannot be claimed. **Production has more conditions, and one of them cannot be met yet**, so every report still has the whole mark.

## What the laboratory decides

Nothing here has a default, and a file without one of these is refused. The numbers in the example are invented. The design of the pipeline proposes more than 99% for SNVs, and more than 98%
for indels, structural and copy-number variants, and repeat expansions. It also says that some laboratories accept 95 to 98%. The laboratory has to confirm them.

| Field of the [criteria](src/gwflow_ont_acceptance/criteria.schema.json) | Question |
| --- | --- |
| `classes` | Which classes of variants can a report show? A class that is missing here does not appear in the evaluation, so nobody is warned about it. The report finds a class by its key, and [this table](../gwflow-ont-clinical-report/README.md#the-report) has the keys, such as `snv` and `copy_number`. A class can also have another key, such as one for indels in homopolymers. The report then shows it, but no variant belongs to it. |
| `sensitivity.target` | Which share of the known variants must be found at least? |
| `precision.target` | Which share of the calls must be true at least? Or `"precision": null` for no target. |
| `shown_by` | Which evidence decides: `scores` of a benchmark genome, or variants that another method `confirmed` in patients? |
| `scores` | Which callset, scorer, stratum, type, and size stand for this class? Only the [final callset](../../pipelines/gwflow-ont-benchmark/README.md#what-is-scored) of the production arm, `A3.resolve_pass`, can support a claim. For a class that the report recognises, the row must match its type. For example, `snv` needs `SNP`. |
| `other_basecall_models` | Does evidence count from reads of a basecall model that the release does not accept for patients? This choice does not make a published alignment count. |

## Keep the campaign with the scores

For each scores file, give the path to the exact `campaign.json` written by benchmark validation.
The evaluator checks its SHA-256, the genome, purpose, run IDs, models, target depth, and seed.
It compares the benchmark package version and science profile checksum with the release.
Keep the original file unchanged, including its formatting. A regenerated file can have another checksum.

The acceptance record carries the campaigns and the scope of each score, including the truth version, chromosomes, stratum,
variant type, length limits, and scorer limitations. The report states the regions that were scored.
It does not check membership of an individual variant in those regions.

## How it decides

A class can be claimed if every target of it is shown. A target is shown if **the exact (Clopper-Pearson) one-sided 95% lower bound** reaches it. So the smallest numbers are:

| Target | None missed | One missed | Two missed |
| --- | --- | --- | --- |
| 95% | 59 | 93 | 124 |
| 98% | 149 | 236 | 313 |
| 99% | 299 | 473 | 628 |

If there are too few, the evaluation says how many more are needed, on the condition that all of them are right. If the share itself is below the target, more of the same would not help, so it gives the reason
and no number.

**These never count.** The evaluation lists them apart, each with its reason:

- **A genome that the rules were chosen on.** Scores with `"purpose": "fit"` cannot also show that the rules work. This is so for all large variants and copy-number variants of the benchmark: only HG002 has a
  truth for them, and the rules were chosen on it. So these classes need variants that another method confirmed in patients, however good the scores are.
- **A published alignment, even in a mixed campaign.** It can help choose an arm. The accuracy quoted in a report requires reads that the laboratory sequenced.
- **Confirmed variants that helped to choose a rule.** A person says so with `"purpose": "fit"`.
- **The kind of evidence that the criteria do not name for the class.** The two kinds are never added, because three million variants of one genome would hide every variant that was missed in a patient.

A job fails if a document cannot be what it says: scores that call HG002 a test, two documents for one class, a document that belongs to no class, or a class whose row is missing. Before that, the Task is not
planned if the evidence is from another release, or if the criteria were fixed after the first result.

**A known variant without a result is no miss and no hit.** It is not in the total. The evaluation shows how many there are, and the bound if all of them counted as missed. The laboratory has to judge whether
that is good enough.

## What the numbers cannot show

- **They are only the sensitivity and the precision.** The design also asks for repeated runs, the lowest depth that is enough, every type of specimen, and the ranking of variants. A person judges these.
- **The bound takes the variants for independent.** Those of one person are not. Three million SNVs of one genome give a very narrow bound, and say little about other people. So each number has the number of people
  beside it.
- **The number of variants must be fixed before the first result.** If a laboratory adds variants until the target is reached, the 95% no longer hold. The program cannot see this.
- **The benchmark does not use the graphs of the release.** Those have HG002 in them, so it uses graphs without it. The rest of the pipeline is the same.
- **The laboratory still identifies the complete release that made the evidence.** The checks above cannot prove which images were used or verify manually entered counts.

## What was tested

- [test_published_values.py](tests/integration/test_published_values.py) compares the bounds with published ones of NIST and of the R package EnvStats. In the table above, the numbers for 95% and 99% are
  those that Sandia National Laboratories published, up to nine misses, and 149 follows from the recommendation of AMP and CAP. The test names each source. We found no published values for 236 and 313, so exact
  fractions confirmed them once by hand. The tests run the Task with the real SciPy 1.17.1 in the image.
- [test_evaluation.py](tests/integration/test_evaluation.py) has a case for every rule on this page.
- [tests/test_acceptance.py](../../../tests/test_acceptance.py) goes from the evidence to production's check of the record.
- **All evidence is invented.** No release has been validated, and the program has not read scores of a real genome. The example follows the
  [schemas](../../types/gwflow-ont-scores/README.md) that the real scorers follow.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) judges invented evidence for an invented release. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-acceptance` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root. SciPy has the BSD-3-Clause license.

```bash
./dev lock packages/tools/gwflow-ont-acceptance/images/runtime/envs/runtime
```
