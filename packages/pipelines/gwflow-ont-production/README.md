# gwflow-ont-production

The clinical production pipeline. So far it checks a delivery, turns each run into one filtered uBAM, aligns each sample once, stops
a sample whose alignment cannot be used, and calls the variants of the others. Two people review the results, and a second run writes the report.

**This version does not verify the identity of a sample.** It checks that every file holds the sample ID in the manifest, but it cannot see that a specimen was swapped before
sequencing. Confirm the identity in another way before results are used.

**No minimum depth is set**, so a sample with a low mean depth can pass. Every [verdict](#when-a-sample-stops) states both in `limitations`.

## Check a delivery

Write a [run manifest](../../types/gwflow-ont-samples/README.md#run-manifest) for the samples, and check it in the run directory.

```bash
gwflow-ont-production validate delivery.json --bundle /path/to/bundle.json --image /path/to/read-intake.sif --jobs 8
```

- `--bundle` names the manifest of the reference bundle, which lists the accepted basecall models. The checksum of every file in the
  bundle is checked first, which takes minutes for a full-size bundle.
- `--image` is the image of [gwflow-ont-read-intake](../../tools/gwflow-ont-read-intake). Only uCRAM files need it.
- `--jobs` is the number of files to read at the same time. Every file is read once from start to end, so submit this as a Slurm
  job for full-size samples. One process needs an estimated 15 to 45 minutes for 100 gigabases. Read names go to `TMPDIR`.

| Exit code | Meaning |
| --- | --- |
| 0 | The delivery is accepted. `run.json` holds the normalised manifest. It has referral data, so other users cannot read it. The umask decides whether the group can. |
| 1 | The delivery is refused. Every problem is one line on the error output, as soon as it is found. No manifest is written, and an earlier `run.json` stays as it was. |
| 2 | The delivery was not read, for example because the bundle is damaged, or because there are uCRAM files but no image. |

| Refused | Reason |
| --- | --- |
| POD5, FAST5, FASTQ, and SAM files | The pipeline starts from basecalled uBAM or uCRAM. |
| Aligned BAM and CRAM files, and unaligned reads taken from them | The delivery must be what the sequencer wrote. |
| Files that are missing, damaged, cut off, or different from their checksum | A partial transfer must never be analyzed. |
| A read group with another sample, run, or model than the manifest, or a model that is not accepted | The callers were validated on the accepted models only. |
| Different barcodes or different models within one sample | They point to mixed samples, or to a configuration that was not validated. |
| Reads without a read group, or without `MM` and `ML` although the read group names a modified-base model | The file was changed after basecalling. |
| Reads without the mean Q-score `qs:f` | The quality filter needs it. See [its definition](../../tools/gwflow-ont-read-intake/README.md#quality-of-a-read). |
| A read ID that occurs twice anywhere in the manifest | The same data was delivered twice, or under two samples. |
| Everything that the manifest's schema forbids, such as long Instance keys | See the [schema](../../types/gwflow-ont-samples/src/gwflow_ont_samples/run-manifest.schema.json). |

An aligned file or a file in another format is not read further, so its checksum is not compared.

## Run

Copy [workflow.py](example/workflow.py) and [site.toml](example/site.toml) into the run directory, beside `run.json`, and set the
[site profile](#site-profile). gwflow loads `workflow.py` on every command, so it reads no large file. It checks the manifest's schema,
that `validate` has read every open sample, that the bundle accepts their basecall models, and that the files of the bundle have the
right size. The intake Task compares the reads with the digest again.

| Task | Key | Results | Content |
| --- | --- | --- | --- |
| `intake` | `S1.R1` | `S1/intake/R1/` | The [filtered reads](../../tools/gwflow-ont-read-intake/README.md#what-the-task-does) of one run, and their metrics |
| `align` | `S1.A3` | `S1/A3/` | One alignment of all runs of the sample, and the [gate](../../composites/gwflow-ont-gated-alignment) that judges it. It has a Task and a folder for the alignment, for each check, for the `verdict`, and for the `gate`. |
| `deepvariant` | `S1.A3` | `S1/A3/deepvariant/` | The [small variants](../../tools/gwflow-ont-deepvariant) as VCF and gVCF, with one copy of chrX and chrY if the karyotype is clearly XY. It runs only after the gate. |
| `longcalld` | `S1.A3` | `S1/A3/longcalld/` | The [small, structural, and mosaic variants](../../tools/gwflow-ont-longcalld) that longcallD finds, as three callsets. It runs only after the gate. |
| `sv` | `S1.A3` | `S1/A3/sv/` | The [structural variants](../../composites/gwflow-ont-sv-evidence) of Sniffles2, cuteSV, and SVPG, each in a folder, and one callset with those of longcallD in `consensus`. It names the callers of each variant, and has genotypes of kanpig. It runs only after the gate. |
| `cnv` | `S1.A3` | `S1/A3/cnv/` | The [large copy-number variants](../../composites/gwflow-ont-cnv-evidence) that callers see in the read depth, as one callset. It has a Task and a folder for each caller, and for `merge`, whose `cnvs.json` lists the callers behind each variant and those that did not run. It runs only after the gate. |
| `review` | `S1.A3` | `S1/A3/review/` | The [review record](#review-and-report) without signatures, after all other Tasks of the sample |
| `report` | `S1.A3` | `S1/A3/report/` | The [report](../../tools/gwflow-ont-clinical-report). It is planned only when the signed record is valid. |

Results are grouped by sample, arm, and stage. `A3` is the arm that aligns with minimap2, and the only one in production until the benchmark
has compared the arms. gwflow does not allow a Task's results directory to change after the first run of a store.

To close a sample, set `"closed": true` in `run.json`. The other samples do not have to be read again.

## Review and report

1. After the first run, copy the record that the pipeline prepared. Its mode then lets nobody outside your group read it.

   ```bash
   mkdir -p reviews && install -m 660 results/S1/A3/review/unsigned.json reviews/S1.json
   ```

2. Two people review the results. In `reviews/S1.json`, they enter `sample_id` from the referral, the `candidates` with their decisions, and one signature each. See the
   [review record](../../types/gwflow-ont-samples/README.md#review-record), and what it does not prove.
3. Run `gwflow run` again. It plans only the report, `S1/A3/report/report.html`. The report needs no network, so the file can be copied anywhere.

A record that cannot be used stops no other sample. Every gwflow command then writes a line such as this one to its error output:

```text
No report for S1: reviews/S1.json: these results changed after the review: deepvariant/vcf
```

| Reason | What to do |
| --- | --- |
| The record breaks its schema, or two signatures are of the same person | Correct the record. |
| It is for another sample, or its sample ID is not the one in the run manifest | Find out which sample was reviewed. |
| Sequencing runs, results, or the release of the pipeline, the science profile, or the reference bundle changed after the review | Review the sample again, from step 1. |
| The pipeline has not finished the results | Wait, or look for a failed job. |
| A quality gate stopped the sample | A stopped sample gets no report. See [below](#when-a-sample-stops). |

- **The report cannot show large copy-number variants yet**, so they cannot be `candidates`. The record covers them as `cnv/cnvs`, which is the file `S1/A3/cnv/merge/cnvs.json`.
  The report names that result, and says that it does not tell whether any variant was found.
- **The report can show a structural variant only if it has a genotype with at least one copy.** `S1/A3/sv/consensus/consensus.vcf.gz` is the callset `sv/consensus_vcf`.

  | Record in the consensus | Can it be reported? |
  | --- | --- |
  | Deletion or insertion with a genotype such as `0/1` | Yes |
  | Deletion or insertion with `./.` or `0/0`, because kanpig did not try it, had no answer, or found no copy | Only from `longcalld/sv_vcf`, if longcallD found it with a genotype |
  | Inversion, translocation, or duplication. A duplication that a caller wrote as an insertion counts as one. | No. kanpig gives them no genotype, and an allele such as `<INV>` does not say where the variant ends. |

  The callers did look for all of these. So the report says that it cannot show those without a genotype, and names the result `sv/consensus_raw_calls`. That is
  `S1/A3/sv/consensus/raw_calls.tsv`, which lists every call. **The reviewers have to read it**, because the report does not say whether it holds an inversion.
- gwflow restores or repeats a result whose file was changed by hand. While results are computed again, only the job of the report can see that they differ. It then fails with the same reason.
- A new signature makes a new report and removes the earlier one, so keep a copy of what was sent out.
- **Every report says "Not validated for clinical use"** until the [release manifest](#site-profile) has an acceptance record. That record has to be for exactly this version of
  the pipeline, the science profile, and the reference bundle. A run with local `images` always has the mark, because nothing here compares them with the accepted ones.
  No other setting takes the mark off. The pipeline trusts the manifest as it is, so protect that file.

## When a sample stops

If the alignment of a sample cannot be used, the job `gate` of `align__S1.A3` fails with a message that starts with `QUALITY STOP`. Nothing after it runs for that sample, and the other
samples continue. Any other failure is a technical one.

1. Read `S1/A3/verdict/verdict.json`. It lists every metric with its value, limits, outcome, and what to do. The job log shows only a part, because other users can often read it.
2. If more reads can save the sample, add the new run to the delivery manifest, and run `validate` and `gwflow run` again.
3. Otherwise, close the sample in `run.json`. A new attempt with the same data ends the same way.

A **flag** does not stop a sample. Someone has to look at it before the report. An abnormal karyotype is a flag. So is a check that could not run, for example because the
reference bundle lacks its files. The names in the bundle are `contamination_ud`, `contamination_mu`, `contamination_bed`, and `depth_regions`. See the
[checks of the gate](../../composites/gwflow-ont-gated-alignment/README.md#checks). A sample is not a flag because its identity was not verified, as that holds for every sample.

**The folders of a delivery are visible to other users of a compute node** while the intake Task runs, because gwflow passes the folder of every input
file to Apptainer as an argument. MinKNOW's [default folders](https://software-docs.nanoporetech.com/output-specifications/latest/minknow/output_structure/)
contain the sample ID. Deliver to folders without it if other users must not see it. No other command line
of the pipeline holds the sample ID.

## Site profile

[site.toml](example/site.toml) holds what differs between clusters. It cannot change a parameter of the science profile.

| Table | Content |
| --- | --- |
| `workflow` | The arguments of gwflow's `Workflow`: storage roots, and the defaults of all jobs, such as `queue` (the partition) and `account` |
| `reference` | `bundle`, the manifest of the reference bundle. Use the one that `validate` used. A relative path starts at the run directory. For the stage `sv`, it must have `tandem_repeats_bed` and `minigraph_gfa`. |
| `release` | `manifest`, the manifest of the pipeline release. It is optional. Only its `acceptance` is read: an object with `outcome` (`accepted`), `release` (as in a review record), `record` (the name of the acceptance record), and `accepted_on`. |
| `resources` | Cores, memory, and walltime of every stage, and of each Task within `align`, `sv`, and `cnv`. More memory or time keeps finished results. Another number of cores computes the stage again, with everything after it. |
| `images` | Local images by stage, and by Task within `align`, `sv`, and `cnv`, for development builds without published images |

## Science profile

[science-profile.toml](src/gwflow_ont_production/science-profile.toml) holds the parameters that decide results, such as the
read-quality cut-off. It is part of the package, so it changes only with a release, and a run directory cannot override it.

- Each stage has one table, whose names are those of the parameter record in the tool package. `science_parameters("intake")` returns it.
- A value in the `provisional` table of its stage has not been validated by the benchmark. Move it up when it has. The verdict of a sample marks the checks that use
  such a value. So far, all limits of the gate and all values of longcallD and of the stages `sv` and `cnv` are provisional. Their sources are in comments.
- The model of a caller is not in the profile. The reference bundle names it for each basecall model, in `caller_models`. Production refuses a bundle that names none.
- **cuteSV, SVPG, and longcallD need a fixed number of supporting reads**, so these values fit only some depths. They are the defaults of the tools, until a depth is chosen. Sniffles2 finds the number from the depth.
- `with_spectre` in the table `cnv` switches Spectre on. It is off, because its license is not cleared for clinical use. The plan is complete without it, and the CNV callset says that Spectre did not run. If
  you switch it on, Spectre uses the small variants of DeepVariant.
- Raise `version` with every change of a value. No Task depends on the version, so only the Tasks that use a changed value run again.

## Test a checkout

Run `./dev check gwflow-ont-production` from the repository root. The tests use synthetic reads. Most of them only plan Tasks. One runs the
pipeline from `validate` to the callers with the real tools and this science profile, on three invented samples. Only DeepVariant has a [stand-in](../../tools/gwflow-ont-deepvariant/README.md#test-a-checkout). See the repository's [contributor instructions](../../../AGENTS.md).
