# Guide for the operator

This is for the person who runs samples. You do not need to know how the pipeline is built. The [README](../README.md) says what each result is.

| I want to | Section |
| --- | --- |
| start a sample | [Start a case](#start-a-case) |
| see how far it is | [Look at the progress](#look-at-the-progress) |
| know what to do after "A quality gate stopped" | [A quality gate stopped a sample](#a-quality-gate-stopped-a-sample) |
| know what to do after a failed job or "Submission interrupted" | [A job failed](#a-job-failed) |
| run a sample before all others | [An urgent sample](#an-urgent-sample) |
| analyze a child with its parents | [A family](#a-family) |
| get the review to the reviewers, and the report to the clinician | [Review and report](#review-and-report) |
| correct the symptoms, a consent, or a delivery | [Correct something](#correct-something) |
| close a sample, and free disk space | [Close and clean up](#close-and-clean-up) |
| know who can read a file | [Who can read what](#who-can-read-what) |
| plan the cluster | [Size](#size) |

## What nobody has tried yet

**The pipeline has not run on Slurm, or on a cluster at all.** It has run on local workers, with invented samples. Before the first real sample, somebody has to try on the cluster:

- `gwflow run`, `gwflow status`, `gwflow cancel`, and `gwflow clean --delete`, all with Slurm and the shared file system;
- every step below with the mark **(Slurm)**. They are from the documentation of Slurm, gwf 3.0.0, and gwflow 1.2.0;
- how long the commands of gwflow take there. All times below are from a workstation, with the files in memory and with commands that do nothing. They are longer on a shared file system, and nobody knows by how much;
- the times and the memory of the jobs. Most of them are guesses.

The laboratory also has [some things to decide](#what-the-laboratory-has-to-decide) before the first real sample.

## One directory for each case

**A case is one sample, or one family. Give each case its own run directory.** Do not collect samples in one directory: every command of gwflow then gets slower for all of them, and a stopped sample can hold up the others. With six finished samples in one directory, `gwflow status` took 7 minutes, and with one 1 to 2 minutes.

```text
/path/to/cases/CASE/
  delivery.json   You write it: the samples, the referral, and the delivered files.
  run.json        `validate` writes it.
  workflow.py     A copy, the same for all cases.
  site.toml       The settings of the cluster.
  reviews/        The signed records.
  referrals/      The pipeline writes it.
  results/        The results.
  work/, .gwf/    The files of gwflow. Never change them by hand.
```

- **Do not put a name, a sample ID, or a civil registration number in `CASE` or in the key of a sample.** Other users of the cluster can see both.
- **Give each sample a key that no other case has.** The jobs of all cases are in the same queue of Slurm, and only the key tells them apart. This guide uses `S1`, `S2`, and `S3`.
- **Always use the same account and the same login node for a case.** gwflow needs both.
- **Do not move a case** after its first `gwflow run`.
- **Run one command of gwflow at a time in a case.** Another one waits until the first is finished. Different cases do not wait for each other.

These files can be the same for all cases:

| File | Shared? |
| --- | --- |
| The Conda environment, the images, the reference bundle, and the release manifest | Yes. `site.toml` has their absolute paths. |
| `site.toml` | A link to one file works. But a change then counts at once for every open case, and another number of cores computes finished results again. **With a copy, a case stays as it began.** An urgent case needs a copy. |
| `workflow.py` | Only as a copy. With a link, it looks for `run.json` beside the original file. |
| `delivery.json`, `run.json`, `reviews/`, and `referrals/` | Never. They belong to one case. |

**To see all cases,** list what each of them has. This is quick, because it does not ask gwflow:

```bash
cd /path/to/cases
for case in */; do
  printf '%-26s aligned: %s  reviews: %s  reports: %s\n' "$case" "$(ls -d "$case"results/*/A3/align 2>/dev/null | wc -l)" \
    "$(ls "$case"results/*/A3/review/review.html 2>/dev/null | wc -l)" "$(ls "$case"results/*/A3/report/report.html 2>/dev/null | wc -l)"
done
```

If a case has fewer reviews than aligned samples, it still runs, or a gate or a failure stopped it. If it has fewer reports than reviews, it waits for the reviewers.

## Start a case

1. Activate the environment of the release, and make the directory. **It must have this mode before the first command runs in it.** Only your account and its group can then look into it.

   ```bash
   conda activate /path/to/release/environment
   mkdir -m 750 /path/to/cases/CASE
   cd /path/to/cases/CASE
   cp /path/to/release/workflow.py /path/to/release/site.toml .
   ```

2. Write `delivery.json`, the [run manifest](../../../types/gwflow-ont-samples/README.md#run-manifest). The laboratory sets up `site.toml` once, so change nothing in it.
3. Check the delivery. This reads every delivered file once, and needs an estimated 15 to 45 minutes for 100 gigabases, so give it to Slurm **(Slurm)**:

   ```bash
   umask 007
   sbatch --job-name=validate --cpus-per-task=8 --mem=8G --time=06:00:00 --output=validate.log \
     --wrap "gwflow-ont-production validate delivery.json --bundle /path/to/bundle.json --image /path/to/read-intake.sif --jobs 8"
   ```

   **Never leave out `umask 007`.** A message about a delivery can name the sample ID and values of the referral. With this line, only your account and its group can read `validate.log`.

   | The end of `validate.log` | What to do |
   | --- | --- |
   | `Accepted 9000000 reads in 1 runs. Wrote run.json.` | Go on. |
   | `Refused with 2 problems. No manifest was written.` | Each problem has a line above it. The README has [every reason](../README.md#check-a-delivery). Correct the delivery, and check it again. |
   | Something else | The delivery was not read. The message says why, for example because the bundle is damaged. |

4. Look at the plan. This submits nothing.

   ```bash
   gwflow run --dry-run
   ```

   For a new sample with one run, the last line is `Would submit 176 jobs across 46 Tasks.` [Other cases](#size) have other numbers. If the number is lower, the reference bundle lacks files for some checks or modules.
5. Submit all jobs. The command ends when Slurm has them, and nothing has to stay open after that.

   ```bash
   gwflow run
   ```

   The last line is `Submitted 176 jobs across 46 Tasks.` With the previous plan, submitting took 8 seconds for one sample and 60 seconds for a family of three. If the connection breaks before the last line, run it again. For any other end, see [A job failed](#a-job-failed).

## Look at the progress

**Use the quick ways first.** They do not ask gwflow:

- **The queue of Slurm** shows the jobs of a sample by name **(Slurm)**:

  ```bash
  squeue --me --format="%i %T %M %R %j" | grep 'S1[.]A3'
  ```

  The name of a job has the Task and the sample, such as `phase__S1.A3__methylation`. `child_12_align__S1.A3_5_align__align_R1` is the job `align_R1` of the Task `align__S1.A3/align`. The numbers only count letters. After the name, each job has two long codes. Jobs with `gwflow_prepare` or `gwflow_complete` belong to gwflow itself.
- **A folder with results** is there as soon as its Task is finished. `review/review.html` is the last one before the reviewers.

  ```bash
  ls -tr results/S1/A3
  ```

**Then ask gwflow, first about an early Task.** This one took a second, also for a finished sample:

```bash
gwflow status 'align__S1.A3'
```

The Tasks run in this order: `intake`, `align`, `calls`, `backbone`, `phase`, `haplotag`, `modules`, `integration`, `annotation`, and `review`.

| State | Meaning |
| --- | --- |
| `queued`, `preparing`, `running`, `finishing` | It is on its way. |
| `reusable` | It is finished. The next run uses its result again. |
| `failed` | [A gate stopped the sample](#a-quality-gate-stopped-a-sample), or [a job failed](#a-job-failed). Every Task that waited for it says `failed` too, although it never ran. |

**The status of a whole case gets slow when the case is nearly finished.** For every Task, gwflow checks all Tasks before it once more. It takes minutes, but it does not hang:

| Command | One sample | A family of three |
| --- | --- | --- |
| `gwflow status`, before the first run | under 1 second | under 1 second |
| `gwflow status`, all jobs in the queue | 1 second | 3 seconds |
| `gwflow status 'align__S1.A3'`, all finished | 1 second | 2 seconds |
| `gwflow status 'review__S1.A3'`, all finished | 1.5 minutes | 5 minutes |
| `gwflow status`, all finished | 1 to 2 minutes | 6 minutes |
| `gwflow run`, nothing left to do | 1.5 minutes | 7 minutes |

- **Do not start a second command while one runs.** It waits for the first one. A status of one second waited a minute in a test.
- `gwflow status --grouped` gives a short table.
- You do not need `gwflow wait`. It asks for the status again and again, and holds up every other command in the case.

## A quality gate stopped a sample

Two [gates](../README.md#when-a-sample-stops) judge each sample: one after the alignment, and one after the callers. If a gate stops a sample, nothing after it runs for that sample. This is no error of the pipeline. Every command of gwflow then says:

```text
A quality gate stopped S1.A3, and it is still open. Read /path/to/cases/CASE/results/S1/A3/verdict/verdict.json. Close the sample in run.json, or add a run to it. Otherwise, the next `gwflow run` can end early for every sample.
```

The message does not say why, because the reason can be about the person, such as the number of their chromosomes. The log of the gate has a line that starts with `QUALITY STOP`, and names no reason either. It is also the same for a sample that passed and for one with a flag. Other users can often read it.

1. **Read the verdict** that the message names. It lists every metric with its value, limits, outcome, and what to do.
2. If the first gate stopped the sample (`S1/A3/verdict/verdict.json`), more reads can save it. Add the new run to `delivery.json`, and run `validate` and `gwflow run` again. The message stays until the gate has judged the new reads.
3. If the second gate did (`S1/A3/calls/verdict/verdict.json`), find the cause first, because another run of the same library can have the same fault. All callsets are in `S1/A3/deepvariant`, `longcalld`, `sv`, and `cnv`. Read them together with the first verdict:
   - Too many variants, or a ratio near that of random errors: look at the read quality and the contamination, and at the basecall model of the run. Then sequence again, if needed with a new library.
   - A chromosome without any SNV: data were lost. The verdict says for each of DeepVariant and longcallD how many chromosomes are missing, and where to look. Compare the size of the delivered files with the sequencer, and look at the reads on that chromosome. Report it to whoever maintains the pipeline if the reads are there.
   - No variant at all: this is an error of the pipeline or of the reference bundle, and not of the sample. Report it to whoever maintains the pipeline, and leave the sample open.
4. **Otherwise, close the sample** before the next `gwflow run`. Set `"closed": true` for it in `run.json`, and in `delivery.json` too. A new attempt with the same data ends the same way. A closed sample keeps its results, but gets no report.
5. Some jobs of the sample can now never start. The laboratory's Slurm is set up to cancel them itself, but nobody has tried this with the pipeline. If `squeue` still shows them, with the reason `DependencyNeverSatisfied`, remove them. This works also after you closed the sample **(Slurm)**:

   ```bash
   gwflow cancel '*__S1.*' --dry-run
   gwflow cancel '*__S1.*'
   ```

   If the sample is a parent, some jobs of the comparison and of the child wait for it too. Wait until no job of the case is running, and then select all of them with `gwflow cancel '*'`. This keeps all finished results.

**Nobody can turn a stop into a pass in a run directory.** The limits change only with a [release](../README.md#science-profile). A wrong stop means that the sample needs another way to a result, so report that too.

For what happens to the child of a stopped parent, see [A family](#a-family).

## A job failed

Every failure without `QUALITY STOP` is a technical one. The Tasks that need the failed one do not run. The others go on.

1. **Find the job.** Slurm is the quickest way **(Slurm)**:

   ```bash
   sacct --starttime=now-7days --state=FAILED,OUT_OF_MEMORY,TIMEOUT,NODE_FAIL --format=JobName%200,State,Elapsed,MaxRSS
   ```

   `gwflow status --status failed` names the Tasks, but it is slow for a case that is nearly finished. `--status` takes one state at a time. Look at the first Task of the list. The others only waited for it.
2. **Read its log.** This took a second or two:

   ```bash
   gwflow logs 'modules__S1.A3/severus'
   ```

   It names the jobs of the Task, and gives the command for the log of each one, such as `gwflow logs child_14_modules__S1.A3_7_severus__call --stderr --no-pager`.
3. **Remove the cause.**

   | What you find | What to do |
   | --- | --- |
   | `OUT_OF_MEMORY` or `TIMEOUT` | Give the Task more `memory` or `walltime` in its table of `site.toml`. Finished results stay. Do not change `cores`: that computes finished results again. |
   | `NODE_FAIL`, or a file system that was away | Nothing, or wait until it is back. |
   | A full disk | [Clean up](#close-and-clean-up) finished cases. |
   | A message about a file of the reference bundle or an image | Ask the person who installed it. |
   | Anything else | Give the name of the Task and its log to whoever maintains the pipeline. |

4. **Wait until no job of the case is running.** If `squeue` still shows jobs that can never start, cancel them [as after a gate](#a-quality-gate-stopped-a-sample). `gwflow cancel` also stops the running jobs of the Tasks that you select, so look at its `--dry-run` first.
5. **Run it again.** It repeats only what failed, and what was waiting for it. In a test before graph splitting moved to the reference pipeline, a failed module required rerunning 25 of 177 jobs.

   ```bash
   gwflow run
   ```

**`gwflow run` can also end with `Submission interrupted` and the exit code 1.** Then a job failed while the others were still being submitted, or a stopped sample was still open. Jobs that Slurm already has go on. Close the stopped sample, or repair the failure. Then run `gwflow run` again, until the exit code is 0. `echo $?` right after the command shows it.

**If gwflow says that a job is unresolved, or that it cannot confirm that a job has stopped,** it does not know if the job still runs. Look for it in `squeue`, and wait until it is gone. **Do not use `gwflow recover` without the person who maintains the pipeline.** It tells gwflow that nothing of the Task runs anymore. If that is wrong, two jobs can write the same result.

## An urgent sample

1. Give it its own case, as every sample. Then it never waits for the commands of another case.
2. Before the first `gwflow run`, name the faster queue in the `site.toml` of this case. The file must be a copy, and no link to the shared one. Ask the administrators of the cluster for the values **(Slurm)**:

   ```toml
   [workflow.defaults]
   walltime = "01:00:00"
   queue = "PARTITION"
   qos = "URGENT"
   ```

3. Go on as for [any other sample](#start-a-case).

- **The partition must fit the [largest jobs](#size).** Otherwise, Slurm refuses them, or they wait forever.
- If the jobs are already in the queue, the change counts only for jobs that are submitted later. `gwflow cancel` and then `gwflow run` submit the rest again. Finished results stay.
- If the sample is in a case with others, submit it first with `gwflow run '*__S1.*'`, and then the others with `gwflow run`.
- Tell the two people who sign before the review is ready. The pipeline cannot make this step faster.

## A family

`families` in the [run manifest](../../../types/gwflow-ont-samples/README.md#run-manifest) names a child, the `proband`, and one or both parents. **All of them are samples of the same case.** The README says [what the comparison finds](../README.md#families). If everything goes well, one `gwflow run` is enough for all of them.

**The child waits for its parents.** It gets no ranking, no review, and no report as long as a parent is open in `run.json` and not finished. Otherwise, somebody could take a comparison that is still missing for one that found nothing. Every command of gwflow says who waits for whom:

```text
S1.A3 waits for S2.A3: stopped by a quality gate
S1.A3 waits for S3.A3: not finished
```

| What happened to the parent | What to do |
| --- | --- |
| It is not finished. | Wait, or look for a [failed job](#a-job-failed). |
| A quality gate stopped it. | Deliver more reads, or [close the parent](#a-quality-gate-stopped-a-sample). You can do so at any time. Then run `gwflow run` again. |

The child then goes on without a closed parent. The review and the report say that this parent was not compared.

**Close the samples of a family together,** and only when the report of the child is out. A closed parent is not compared, also if its results are there. So the comparison of a child that is still open would be made again without that parent, and the review would need new signatures.

**A case can become a family later.** Use the directory of the child. Add the parents and the family to its `delivery.json`, and run `validate` and `gwflow run`. The delivered files of the child must still be there, because `validate` reads them again.

- The results of the child up to `integration` are used again. Only its comparison, ranking, and review are made. The parents need as long as every new sample.
- An earlier review of the child counts no longer, so it needs new signatures. A report that was already sent out is not changed.
- If a parent already has its own case, it is still analyzed again in the case of the child. A case cannot use the results of another one.
- If the child is urgent, start it alone, and add the parents later in this way.

### Who opens the check of a family

**The pipeline does not check the identity of a sample. So `results/families/F1/A3/check/check.json` is the only place where a swapped tube or another biological parent becomes visible.** It is a flag, and no verdict.

- **No message, no job log, no file name, and no review record tells its outcome.** If the samples do not fit together, the result of the child is `withheld`. The reviewers then read only that the laboratory has to settle a question about the samples first. They must not get more than that, because the answer can be about the parents and not about a mistake.
- **So the laboratory has to name a person who opens this file for every family, before the review of the child.** This person decides whether to look for a swap, and who else has to know. Nobody has been named yet. **This must be settled before the first family is analyzed.** Only the account that ran the pipeline can read the file, so this person needs that account, or a protected copy.
- **If you are the operator, ask this person before you copy the review of a child for the reviewers.** You do not need to know the outcome.
- To go on after a mistake was found, correct the manifest: name the right samples, or take a parent out of `families`. The child is then compared with the other parent alone, and `family.json` says that the family has no such parent in the run manifest. No setting shows a comparison that is `withheld`.
- The outcome can also be `not_checked`. Then nobody can tell, for example because of a low depth.
- A chromosome with both copies from one parent (uniparental disomy) is a finding about the child, and not a doubt about the family. The reviewers see it in `segments` of `family.json`.

## Review and report

**Only the account that ran the pipeline can read the results.** So the operator copies them for the reviewers and for the clinician. The laboratory decides about the accounts and the places. In the commands, `REVIEWERS` and `CLINIC` are groups with only the right people, and you have to be in both.

1. **Wait for the review.** `results/S1/A3/review/review.html` is there when it is finished. For a family, ask first [the person who opens the check](#who-opens-the-check-of-a-family).
2. **Copy the whole folder to where the reviewers work,** and the record a second time for the signatures.

   ```bash
   install -d -m 2770 -g REVIEWERS /path/for/reviewers/S1
   install -m 640 -g REVIEWERS results/S1/A3/review/* /path/for/reviewers/S1/
   install -m 660 -g REVIEWERS results/S1/A3/review/unsigned.json /path/for/reviewers/S1/signed.json
   ```

   **The folder has the reads, the symptoms, and the findings of a person, and also reads of the parents.** The copy needs the same protection as the results.
3. **Two people decide.** They open `review.html`, and read its first section before any variant. It has what can change a decision: contradictions, the flags of the [gates](../README.md#when-a-sample-stops), the identity, the depth, the consents, and what did not run. The page explains how to look at the reads in IGV, and how to fill in the record.
   - **IGV without a network** stops at a message for each address that it cannot reach, and waits until somebody presses **OK**. The session has its own genome.
   - In `signed.json`, they enter the `sample_id` from the referral, the conclusion, the entry of each variant and each finding that they decided on, and one signature each. The [review record](../../../types/gwflow-ont-review-record/README.md#review-record) explains every field, and what a signature does not prove.
   - **Some entries need a decision, and there is no report without it:** an unusual number of chromosomes, and each candidate that ClinVar has as pathogenic or likely pathogenic. The page lists them at the start. To leave one out, the reviewers write `leave_out` and the reason as its comment, which the report does not show.
   - Each reported entry needs `about_question`, and in a family also `name_parents`. The [laboratory needs a rule for both](#what-the-laboratory-has-to-decide). An entry that is not about the question is refused if the patient has not agreed to such findings.
   - The README has [what they need to know about the results](../README.md#what-the-reviewers-need-to-know).
4. **Copy the signed record back, and run the pipeline again.** It makes only the report.

   ```bash
   mkdir -p reviews && install -m 660 /path/for/reviewers/S1/signed.json reviews/S1.json
   gwflow run
   ```

   The last line is `Submitted 3 jobs across 1 Task.` If you read `No report for S1` instead, see the table below.
5. **Copy the report for the clinician.** `report.html` needs no other file and no network.

   ```bash
   install -m 640 -g CLINIC results/S1/A3/report/report.html /path/for/clinic/S1.html
   ```

   **Keep a copy of what was sent out, and of its signed record.** A new signature makes a new report, and removes the earlier one from `results`.

**A record that cannot be used stops no other sample.** Every command of gwflow then says why:

```text
No report for S1: reviews/S1.json: these results changed after the review: annotation/variants
```

| Reason | What to do |
| --- | --- |
| The record breaks its schema, or two signatures are of the same person | Correct the record. |
| It is for another sample, or its sample ID is not the one in the run manifest | Find out which sample was reviewed. |
| Its part `quality` or `page` was changed | Restore it from `unsigned.json`. A flag stays in the record, and a signature can have a comment on it. |
| It reports something that is not about the question of the referral, and the patient has not agreed to such findings | Leave it out. |
| Some entries that need a decision have none, or were left out without a reason. The message says how many. | Send it back to the reviewers. The page lists these entries at the start. |
| It was written for an earlier version of the review record | Copy the new `unsigned.json`, and review the sample again. |
| The consent of the patient changed after the review | Run the pipeline, and review the sample again. |
| Sequencing runs, results, or the release of the pipeline, the science profile, or the reference bundle changed after the review. A family that was listed or removed later changes the results too. | Review the sample again, from step 1. |
| The pipeline has not finished the results | Wait, or look for a [failed job](#a-job-failed). |
| A quality gate stopped the sample | A stopped sample gets no report. See [above](#a-quality-gate-stopped-a-sample). |

The job of the report compares the record with the results once more. If it fails, its log has the reason.

**Every report says "Not validated for clinical use"** until the release [counts as accepted](../README.md#when-a-release-counts-as-accepted). No setting takes the mark off. If an accepted release still has the mark at a class of variants, look at the name of that class in the acceptance record. Only the [keys of the report](../../../tools/gwflow-ont-clinical-report/README.md#the-report) count.

## Correct something

**Make each correction in `delivery.json` too.** `validate` writes `run.json` anew from it.

| What is wrong | Where to correct it | What the next `gwflow run` repeats |
| --- | --- | --- |
| The symptoms or the gene panel | `referral` in `run.json`. The reads are not checked again. | The ranking and the review, with 9 jobs. The review needs new signatures. |
| A consent of the patient | `consent` in `run.json` | The review. It needs new signatures. |
| A consent of a parent | `consent` of the parent in `run.json` | The comparison, the ranking, and the review of the child. It needs new signatures. |
| A parent who does not belong to the family | `families` in `run.json` | The same |
| The sample ID, a file, or a model | `delivery.json`, and then run `validate` | Whatever depends on it |

Look at `gwflow run --dry-run` before you submit. It lists every Task that would run again, with the reason.

**If a patient takes a consent back, correct it at once.** From then on, no new report can have a finding beside the question. **The pipeline does not change or remove a report that exists,** and it does not know who has a copy. What happens to these is for the [laboratory to decide](#what-the-laboratory-has-to-decide).

**After every correction that needs new signatures, the old report is still in `results`.** As long as the old record is in `reviews/`, every command of gwflow says why it does not count, and then:

```text
/path/to/cases/CASE/results/S1/A3/report/report.html was made from an earlier review. Do not use it.
```

## Close and clean up

When the report of a case is out:

1. **Keep outside of the case** the report as it was sent, the signed record, `delivery.json`, and `run.json`.
2. **Delete the work files.** They have a second copy of the results. gwflow keeps the results, the logs, and what it needs to use the results again.

   ```bash
   gwflow clean
   gwflow clean --delete
   ```

   The first command deletes nothing. It says `Eligible` for what would be deleted, and `Kept` for the work of a Task that failed or still runs. **Nobody has tried the second command on a shared file system.** It can refuse there with `Managed storage requires atomic no-replace rename`. Then ask the person who maintains the pipeline.
3. **Close the samples** in `run.json` and `delivery.json`, with `"closed": true`. A later command then plans nothing for them.

**Never delete files in `work/`, `results/`, or `.gwf/` by hand** while you still need the case. After the clean-up, gwflow can no longer repair a damaged result. It computes the result again.

## Who can read what

| Files | Who can read them |
| --- | --- |
| Everything in `results/` | **Only the account that ran the pipeline**, whatever the umask. Whoever can look into the directory also sees the names of the files. |
| Work files in `work/` | You, and your group if the umask allows it. They have the reads and the results of the sample. Do not rely on the mode of each file, but keep the directory closed. |
| `run.json`, `referrals/` | You, and your group if the umask allows it. They have the referral and the consents. |
| `validate.log` | You and your group, if `umask 007` came before `sbatch`, as in [Start a case](#start-a-case). It can have the sample ID and values of the referral. |
| `delivery.json`, `reviews/` | As you make them. They have the referral or the findings, so use `chmod 640`. |
| Job logs in `.gwf/logs/` | As your umask says. With `022`, **every user who can look into the directory**. The pipeline writes no sample ID, no referral, and no finding there. |
| Names of the jobs, and their commands | Every user of the cluster. They have the key of the sample. |
| The delivered reads | As they were delivered. While `intake` runs, other users of the node can also see the **names of the folders and files**, because gwflow passes them to Apptainer as arguments. MinKNOW's [default folders](https://software-docs.nanoporetech.com/output-specifications/latest/minknow/output_structure/) contain the sample ID. Deliver to folders without it if others must not see it. No other command line of the pipeline has the sample ID. |
| Your copies for the reviewers and the clinic | As you make them. |

- **Close the directory of a case before the first command runs in it,** with the mode 750 as in [Start a case](#start-a-case), and keep it closed. Then nobody outside your group can read anything in it, whatever the mode of a file is. Without this, every user of the cluster can read the job logs, and sees which samples and results are there.
- **The reference bundle is a result of a pipeline too,** so only the account that made it can read it. Make it and use it with the same account, or give the group access. The benchmark has the same rule.

## Size

These numbers are for GRCh38 with all files of the bundle, and for the science profile of this release. A test compares both tables with the plan.

| What | Tasks | Jobs |
| --- | --- | --- |
| One sample with one run | 46 | 176 |
| Each further run of a sample | 1 | 4 |
| The comparison of a family | 3 | 9 |
| The report | 1 | 3 |

So a family of three has 3 × 46 + 3 = 141 Tasks and 537 jobs before its reports. Two jobs of each Task belong to gwflow. They ask for one core and 1 GB.

These are the jobs of one sample that ask for at least 64 GB or 24 hours in the [example](../example/site.toml) of `site.toml`:

| Task | Jobs | Cores | Memory | Time |
| --- | --- | --- | --- | --- |
| `backbone/graph` | 1 | 16 | 200 GB | 8 h |
| `phase` | 1 | 4 | 128 GB | 12 h |
| `calls/deepvariant` | 14 | 16 | 64 GB | 12 h |
| `calls/longcalld` | 1 | 16 | 64 GB | 12 h |
| `calls/sv/svpg` | 1 | 16 | 64 GB | 12 h |
| `phase` | 1 | 8 | 64 GB | 8 h |
| `modules/severus` | 1 | 8 | 64 GB | 8 h |
| `align/align` | 1 | 16 | 40 GB | 24 h |
| `align/align` | 1 | 4 | 1 GB | 24 h |

- **One node needs at least 200 GB** for the first job. It loads the pangenome graph for the second look at uncertain calls.
- A sample with more runs has the job of 40 GB and 24 hours once for each of them.
- **The disk space of a real sample was not measured.** The results have the alignment twice, once with the haplotypes. The work files have a second copy of both until you clean up.

## What the laboratory has to decide

Nobody has decided these yet, and the pipeline cannot.

| Question | Who is affected |
| --- | --- |
| Who opens `check.json` of each family, and what does this person do if the samples do not fit together? | The child and both parents, and the reviewers, who cannot go on without an answer |
| What happens with a finding beside the question of the referral? The pipeline only refuses it without a consent. | The patient, the reviewers, and the clinician |
| When may a report name a parent? Every answer about a parent is also a result of that parent. | Both parents, also if they are not patients, and the reviewers |
| What is the minimum depth of a sample? Now none is set, so a sample with a low depth can pass, and more variants are missed. The value needs a new release. | Every patient, and whoever has to sequence again |
| What happens to an existing report if the patient takes a consent back? | The patient, the clinician who has a copy, and whoever keeps the records |
| Which accounts run the pipeline, review, and get the report, and where are the copies? | Everybody who works with a case |
