# gwflow-ont-clinical-report

Prepares the review of a sample, and writes its report after two people signed. Python 3.12.

| Name | What it does |
| --- | --- |
| `unsigned_review(sample=, runs=, release=, results=, verdicts=, resources=, image=)` | Retains a review record that lacks only what the reviewers add. It has the SHA-256 checksum of every result, so it reads each file once, also the alignment. It lists the flags of every verdict and the checks that were not assessed. |
| `clinical_report(review=, unsigned=, verdicts=, callsets=, parameters=, resources=, image=)` | Retains the report as one HTML file |
| `SignedReview` | The file of the signed record, its checksum, and what the run manifest says of the sample |
| `ReviewedCallset` | A compressed VCF file from which a variant can be reported, and its description. The report explains the fields of the [integrated callset](../../types/gwflow-ont-integrated-callset). |
| `Release`, `Acceptance`, `ReportParameters` | What the report says of the pipeline |

Results have names such as `align/verdict`: the stage, and the output of its Task. The [review record](../../types/gwflow-ont-samples/README.md#review-record)
uses the same names. [gwflow-ont-production](../../pipelines/gwflow-ont-production/README.md#review-and-report) shows the whole procedure.

## When the report fails

The workflow checks a record before it plans the report. The job checks again what can change until it runs:

- The record is still the one that the workflow checked.
- The record names the checksums of the current results, and the files that the job reads have these checksums. Its list of flags is the one that the pipeline wrote.
- No verdict says stop.
- Each variant to report is in its callset, and the sample carries it. The genotype, the filter, and the fields `ZYGOSITY`, `WHY_CHECK`, `CALLERS`, `ERROR_MODES`, and `CONFIRM` in INFO come from
  the callset, so nobody types them. The report says "Not stated" if a callset lacks one of them. Only the job can check this, because it reads the whole file. A variant without a genotype, such as `./.`, cannot be reported.

A message names the result or the number of the candidate, but never a person or a finding, because other users can often read job logs.

## What the report says

| Section | Content |
| --- | --- |
| Reported variants | For an accepted release, the classes of variants that were validated. The variants that the reviewers decided to report, each with its zygosity and genotype, the filter with every reason for `check`, the callers, their kinds of evidence, and the rules by which another method has to confirm it. Below the table, the report explains each word that it uses, and gives the reason of each rule. A genotype with a phase has its phase block, because the order of the copies means nothing outside it. A variant that is in the callset twice has a line for each record. |
| Quality of the sample | Every check of every verdict, first the flags and the checks that were not assessed, each with its reason |
| What was not assessed, and the limits of this report | The `limitations` of every verdict, such as that nobody verified the identity of the sample. Checks that were not assessed, and those with provisional limits. The results that the report cannot show, by name, without saying whether they hold a variant. What the pipeline does not look for. |
| How the results were made | The releases, the validated performance of each class of variants, the models of each run, the callsets, and the settings without validation |
| Review | Who signed, as the record says |

- **Mark.** Without an `Acceptance`, the report says "Not validated for clinical use" in its title, at the top, in every section, and on every printed page.
  With an `Acceptance`, it says so only for the classes of variants that the record names as not claimable, and names them each time. No parameter turns this off. A new section gets the mark by itself if it is made with `Page.section`. The pages were checked by printing a report to PDF with Chromium.
- **A variant of a class that was not validated can still be reported.** The report does not know the class of a variant, so it only says which classes were validated.
- **Text from people.** Names, comments, and values from the manifest reach the job in files, and never in its command. The report is built as a tree
  and escaped when it is written, so no text can change its structure. Control characters are shown as `�`.
- **No network.** The report has no script, no link, and no address, and its content security policy forbids to load anything.
- **Same inputs, same bytes.** The only date is that of the last signature.

Add a section with one more function that takes the `Page`, and call it in `main` of [report.py](src/gwflow_ont_clinical_report/report.py).

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) prepares the review of one sample. To get its report, copy `results/S1/review/unsigned.json` to `signed.json`, set
`sample_id` to `LAB-1`, fill in both signatures, and run it again. With an acceptance record in [profile.toml](example/profile.toml), the mark
is gone. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-clinical-report` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. The results are invented. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-clinical-report/images/runtime/envs/runtime
```
