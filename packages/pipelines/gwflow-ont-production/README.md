# gwflow-ont-production

The clinical production pipeline. So far it checks a delivery, turns each run into one filtered uBAM, aligns each sample once, stops
a sample whose alignment cannot be used, calls the variants of the others, and stops a sample whose calls cannot be right. It then merges all callsets into one, in which each variant has its
callers and a tier. [Modules](../../composites/gwflow-ont-targeted-modules) judge what the callers cannot. The [integration](../../tools/gwflow-ont-integration) puts everything into one last callset, and lists every place that nobody could judge. The [annotation](../../composites/gwflow-ont-annotation) ranks its candidates offline.
Two people review the results on one page, and a second run writes the report.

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
| Aligned BAM and CRAM files, and unaligned reads taken from them, for example with `samtools reset` | The delivery must be what the sequencer wrote. |
| The public reads of the GIAB genomes, by their run ID | Only the benchmark uses them. A GIAB genome that the laboratory sequences itself is a sample like any other. |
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
[site profile](#site-profile). gwflow loads `workflow.py` on every command, so it reads no large file. It also keeps the referral of each open sample in `referrals/`, in files that other users cannot read: `S1.json` for the ranking, and `S1.review.json` with the consent for the review. They always follow `run.json`. It checks the manifest's schema,
that `validate` has read every open sample, that the bundle accepts their basecall models, and that the files of the bundle have the
right size. The intake Task compares the reads with the digest again.

| Task | Key | Results | Content |
| --- | --- | --- | --- |
| `intake` | `S1.R1` | `S1/intake/R1/` | The [filtered reads](../../tools/gwflow-ont-read-intake/README.md#what-the-task-does) of one run, and their metrics |
| `align` | `S1.A3` | `S1/A3/` | One alignment of all runs of the sample, and the [gate](../../composites/gwflow-ont-gated-alignment) that judges it. It has a Task and a folder for the alignment, for each check, for the `verdict`, and for the `gate`. |
| `calls` | `S1.A3` | `S1/A3/calls/` | Everything that calls variants, and the [second gate](../../composites/gwflow-ont-gated-calls), which judges all callsets together. The next four rows are Tasks in it. The folder has the counts, the `verdict`, and the `gate`. It runs only after the gate of `align`. |
| `calls/deepvariant` | `S1.A3` | `S1/A3/deepvariant/` | The [small variants](../../tools/gwflow-ont-deepvariant) as VCF and gVCF, with one copy of chrX and chrY if the karyotype is clearly XY |
| `calls/longcalld` | `S1.A3` | `S1/A3/longcalld/` | The [small, structural, and mosaic variants](../../tools/gwflow-ont-longcalld) that longcallD finds, as three callsets |
| `calls/sv` | `S1.A3` | `S1/A3/sv/` | The [structural variants](../../composites/gwflow-ont-sv-evidence) of Sniffles2, cuteSV, and SVPG, each in a folder, and one callset with those of longcallD in `consensus`. It names the callers of each variant, and has genotypes of kanpig. |
| `calls/cnv` | `S1.A3` | `S1/A3/cnv/` | The [large copy-number variants](../../composites/gwflow-ont-cnv-evidence) that callers see in the read depth, as one callset. It has a Task and a folder for each caller, and for `merge`, whose `cnvs.json` lists the callers behind each variant and those that did not run |
| `backbone` | `S1.A3` | `S1/A3/backbone/` | [One callset](../../composites/gwflow-ont-backbone) with the variants of all callers. Each variant has its callers, their kinds of evidence, and `PASS` or `check`. The calls that did not pass in `tiers` got a second look on a pangenome graph. The `verdict` flags a sample with more of them than are examined. `merge/calls.tsv.gz` says what became of every record of every caller. |
| `phase` | `S1.A3` | `S1/A3/phase/` | The merged callset with the [phase](../../tools/gwflow-ont-longphase) of LongPhase. It has every record of `backbone`, and `UNPHASED` says why a variant has no phase. `genes.tsv` says how completely each gene is phased. |
| `haplotag` | `S1.A3` | `S1/A3/haplotag/` | A second copy of the alignment, in which the reads have the [haplotypes](../../tools/gwflow-ont-longphase/README.md#the-haplotagged-alignment) of these phase blocks. Later Tasks and the reviewers read this one. It needs as much disk as the first copy. |
| `modules` | `S1.A3` | `S1/A3/modules/` | [What the callers cannot judge](#modules), such as the mitochondrial genome. It has a Task and a folder for each module. `unassessed` holds the results of what no module judged. |
| `integration` | `S1.A3` | `S1/A3/integration/` | **[The callset to review](../../types/gwflow-ont-integrated-callset): `integrated.vcf.gz`.** It has every record of `phase`, every mosaic variant, and what only a module found, each with its last tier, the number of copies, every reason against it, and whether another method has to confirm it. `findings.json` has what the modules found, `unanswered.bed.gz` every place that nobody could judge, and `genes.tsv` says for each gene whether it was looked at. Every later step reads these files, and no earlier callset. |
| `family_joint` | `F1.A3` | `families/F1/A3/joint/` | Only for a [family](#families): the structural variants of its samples, [called together](../../tools/gwflow-ont-sniffles2/README.md#call-a-family-together). It has variants of the parents that the child lacks, so it is not for the reviewers of the child. |
| `family_check` | `F1.A3` | `families/F1/A3/check/` | Only for a family: `check.json`, [whether its samples fit together](#who-looks-at-the-check-of-a-family), with the Mendelian errors of each chromosome. **Only the laboratory may see it.** |
| `family_compare` | `S1.A3` | `S1/A3/family/` | Only for the proband of a family: [what the parents say about each variant](../../types/gwflow-ont-family-result) |
| `annotation` | `S1.A3` | `S1/A3/annotation/` | **[The candidates in the order in which to read them](../../types/gwflow-ont-ranked-candidates): `candidate_ranking/candidates.jsonl`**, each with every reason for its place. `ranking.json` beside it says what the ranking could not use, and `annotated.vcf.gz` has every other record with the reason why it is no candidate. [More below.](#annotation) |
| `review` | `S1.A3` | `S1/A3/review/` | The [review bundle](../../tools/gwflow-ont-clinical-report#the-review-bundle), after all other Tasks of the sample: the page for the reviewers, a table of every candidate, the reads around the shown ones, a session for IGV, and the [review record](#review-and-report) without signatures |
| `report` | `S1.A3` | `S1/A3/report/` | The [report](../../tools/gwflow-ont-clinical-report). It is planned only when the signed record is valid. |

Results are grouped by sample, arm, and stage. `A3` is the arm that aligns with minimap2, and the only one in production until the benchmark
has compared the arms. gwflow does not allow a Task's results directory to change after the first run of a store.

To close a sample, set `"closed": true` in `run.json`. The other samples do not have to be read again. **Close the samples of a family together**, because a closed parent is [not compared](#families), also if its results are there.

## Review and report

1. After the first run, copy the directory `results/S1/A3/review` to where the reviewers work, and the record to `reviews`. Its mode then lets nobody outside your group read it.

   ```bash
   mkdir -p reviews && install -m 660 results/S1/A3/review/unsigned.json reviews/S1.json
   ```

2. Two people open `review.html`, and read its first section before any variant. It has what can change a decision: contradictions, the flags of the [gates](#when-a-sample-stops), the identity, the depth, the consents, and what did not run. The page
   explains how to look at the reads in IGV and how to fill in the record. In `reviews/S1.json`, they enter `sample_id` from the referral, the conclusion, the entry of each variant and each finding that they decided on, and one signature each. See the
   [review record](../../types/gwflow-ont-samples/README.md#review-record), and what it does not prove.
3. Run `gwflow run` again. It plans only the report, `S1/A3/report/report.html`. The report needs no network, so the file can be copied anywhere.

**The review bundle has the reads, the symptoms, and the findings of a person, and also reads of the parents.** Only its owner and the group can read it. A copy has to be as well protected.

A record that cannot be used stops no other sample. Every gwflow command then writes a line such as this one to its error output:

```text
No report for S1: reviews/S1.json: these results changed after the review: annotation/variants
```

| Reason | What to do |
| --- | --- |
| The record breaks its schema, or two signatures are of the same person | Correct the record. |
| It is for another sample, or its sample ID is not the one in the run manifest | Find out which sample was reviewed. |
| Its part `quality` or `page` was changed | Restore it from `unsigned.json`. A flag stays in the record, and a signature can have a comment on it. |
| It reports something that is not about the question of the referral, and the patient has not agreed to such findings | Leave it out. |
| The consent of the patient changed after the review | Run the pipeline, and review the sample again. |
| Sequencing runs, results, or the release of the pipeline, the science profile, or the reference bundle changed after the review. A family that was listed or removed later changes the results too. | Review the sample again, from step 1. |
| The pipeline has not finished the results | Wait, or look for a failed job. |
| A quality gate stopped the sample | A stopped sample gets no report. See [below](#when-a-sample-stops). |

- **Every candidate can be reported, also one without a genotype,** such as an inversion, a translocation, a duplication, or a large copy-number variant, and also a finding that is no variant, such as a long repeat. The page and `candidates.tsv` have the entry for the record.
- **The page shows a part of the candidates, and says which rule chose it.** `candidates.tsv` has all of them. Numbers in the table `review` of the [science profile](#science-profile) set how many the page shows.
- **A variant that is no candidate can be reported too.** Write its entry by hand from `S1/A3/annotation/candidate_ranking/annotated.vcf.gz`. An earlier callset cannot be used, because its `PASS` does not know what the other callers, the modules, and the karyotype say. The job of the report compares each entry with that file.
- **`check` means that a person has to look at the reads.** [`WHY_CHECK`](../../types/gwflow-ont-integrated-callset/README.md#whether-it-can-be-believed) has every reason, such as only one kind of evidence, callers that contradict each other, a module that did not find the variant, or a genotype that does not fit the
  number of copies. The reviewers can report such a variant, and the report gives the reasons. `CALLERS`, `ERROR_MODES`, `MERGE`, `DEPTH`, `GRAPH`, and `GENOTYPES` say more. The READMEs of the [merge](../../tools/gwflow-ont-aardvark/README.md#what-the-comparison-says) and of the
  [tiers](../../tools/gwflow-ont-support-tiers/README.md#the-two-tiers) explain them. `S1/A3/backbone/resolve/unresolved.bed.gz` lists all regions with variants that did not pass before the integration. **No local assembly has looked
  at any of them,** as its last column says.
- **Read `ZYGOSITY` instead of the genotype.** The genotype has as many alleles as the karyotype has copies, such as `1` on the only chrX of a man. A variant that seems to be on both copies can be in a deletion of one of them.
- **`CONFIRM` names the rules by which another method has to confirm a variant.** The report gives the reason of each. The laboratory decides about them in the [science profile](#science-profile). So far, every variant and every finding has the mark.
- **Before you say that nothing was found in a gene, look it up in `S1/A3/integration/genes.tsv`.** It says for small, structural, and copy-number variants whether all, some, or none of the gene has an answer, and why.
- **Two variants are on the same copy only if their phase block is the same,** which is `PS` in the callset. With another block, `0|1` in both means nothing.
  This matters for two variants in one recessive gene, where the page and the report say whether both are on the same copy, and who says so. In `S1/A3/phase/genes.tsv`, `complete` means that all variants of the gene that are on one of two copies are in one block. A block can be wrong, so look at the reads and at
  `PHASE_VOTES` before you rely on it. See [how to read a phase](../../tools/gwflow-ont-longphase/README.md#read-this-before-you-use-a-phase).
- **`GENOTYPE_BEFORE` marks a genotype that comes from the pangenome graph.** The field has the genotype of the callers.
- **A variant in SMN1, SMN2, PMS2, GBA1, or a gene that shares their region cannot be trusted.** It is always `check`, with the reason `never_assessed`, and both documents name the genes.
- gwflow restores or repeats a result whose file was changed by hand. While results are computed again, only the job of the report can see that they differ. It then fails with the same reason.
- A new signature makes a new report and removes the earlier one, so keep a copy of what was sent out.
- **Every report says "Not validated for clinical use"** until the release [counts as accepted](#when-a-release-counts-as-accepted). No setting takes the mark off.

## Families

`families` in the [run manifest](../../types/gwflow-ont-samples/README.md#run-manifest) names a child, the `proband`, and one or both parents. Each of them is a sample like any other. When all of them are finished, three more Tasks compare the child with its parents. Without a family, none of them is planned.

- **They find where each variant is from, which ones can be new, and which copy each is on.** Read [what a reader may conclude](../../types/gwflow-ont-family-result/README.md#what-a-reader-may-conclude) first. The files are in `S1/A3/family/`.
- **Nothing here changes a tier.** A variant that seems to be new keeps its `check` or its `PASS`, and is only a candidate.
- **The ranking uses it too.** [The candidates](../../types/gwflow-ont-ranked-candidates/README.md#its-parents) say what the parents say, one that can be new gets points, and the parents often know whether two hits in a gene are on different copies.
- **The review page shows all of this,** with the first variants that can be new, and the reads of both parents beside them. A variant that can be new and does nothing known to a gene is no candidate, so only that table and `new_variants.tsv` have it.
- **The report names a parent only where the reviewers allow it.** Every answer about a parent is also a result of that parent, so the page shows the consent of each one, and the record needs `name_parents` for everything that is reported.

**The child waits for its parents.** It gets no ranking, no review, and no report as long as a parent is open in `run.json` and not finished. Otherwise, somebody could take a comparison that is still missing for one that found nothing. With every gwflow command, the operator reads which sample waits for which one:

```text
S1.A3 waits for S2.A3: stopped by a quality gate
S1.A3 waits for S3.A3: not finished
```

| What happened to the parent | What to do |
| --- | --- |
| It is not finished. | Wait, or look for a failed job. |
| A quality gate stopped it. | Deliver more reads, or [close the parent](#when-a-sample-stops). You can do so at any time. |

The child then goes on without a closed parent. `family.json` says that this parent was not compared, and whether a gate had stopped the sample or it was only closed. If both parents are closed, the child gets a result that says so, and nothing else about a family.

- A parent can have two children in the manifest, and can be the child of another family. Each family has its own Tasks. A sample can be the proband of only one family.
- If you list a family after the report of the child, an earlier review [counts no longer](#review-and-report).
- The pipeline writes `referrals/S1.parents.json` in the run directory, with the consent of each parent and the reason why one is not compared. Other users cannot read it, and no command has its content. A change of the consent in `run.json` repeats only `family_compare`, the ranking, and the review.

### Who looks at the check of a family

**The pipeline does not check the identity of a sample. So `check.json` is the only place where a swapped tube or another biological parent becomes visible.** It is a flag, and no verdict.

- **No message, no job log, no file name, and no review record tells its outcome.** If the samples do not fit together, the result of the child is `withheld`. The reviewers then read only that the laboratory has to settle a question about the samples first. They must not get more than that, because the answer can be about the parents and not about a mistake.
- **So the laboratory has to name a person who opens `families/F1/A3/check/check.json` of every family before the review of the child.** This person decides whether to look for a swap, and who else has to know. Nobody has been named yet. **This must be settled before the first family is analyzed.**
- To go on after that, correct `run.json`: name the right samples, or take a parent out of `families`. The child is then compared with the other parent alone, and `family.json` says that the family has no such parent in the run manifest. No setting shows a comparison that is `withheld`.
- A chromosome with both copies from one parent (uniparental disomy) is a finding about the child, and not a doubt about the family. The reviewers see it in `segments` of `family.json`.
- The outcome can also be `not_checked`. Then nobody can tell, for example because of a low depth.

## Modules

Every module writes [a document of the same form](../../types/gwflow-ont-module-result) for every sample. In it, each region or gene has a finding, no finding, or the reason why it was not assessed.

| Result | File in `S1/A3/modules/` | What it judges |
| --- | --- | --- |
| `modules/locityper_result` | `locityper/result.json` | [Which haplotypes of a pangenome fit genes such as those of HLA best](../../tools/gwflow-ont-locityper#the-genotypes-of-a-sample). This is no diagnosis, and the haplotypes can identify a person. |
| `modules/parakit_result` | `parakit/result.json` | [Some known variants of CYP21A2, and its fusions with the pseudogene](../../tools/gwflow-ont-parakit). It finds only a few of the known variants, so nothing found does not mean that the gene is normal. |
| `modules/mitoscope_result` | `mitoscope/result.json` | [Small variants and large deletions of the mitochondrial genome](../../tools/gwflow-ont-mitoscope). No caller of the whole genome looks there. |
| `modules/homozygosity_result` | `homozygosity/result.json` | [Long stretches in which both copies of a chromosome are the same](../../tools/gwflow-ont-homozygosity). **It can say something about the family**, so follow your rules for such findings. |
| `modules/repeats_result` | `repeats/result.json` | [The length of the repeats that the laboratory has chosen](../../tools/gwflow-ont-repeats), compared with the ranges of STRchive. The result names the release of STRchive. |
| `modules/severus_result` | `severus/result.json` | [Inversions, translocations, and complex rearrangements](../../tools/gwflow-ont-severus). Each finding is `check`, and says whether the phased callset has it too. |
| `modules/modkit_result` | `modkit/result.json` | [The methylation of imprinted regions in each haplotype](../../tools/gwflow-ont-modkit), for research only. It says how much is methylated, and never that this is abnormal. |
| `modules/never_assessed_result` | `unassessed/never_assessed.json` | Nothing: SMN1 and SMN2, PMS2, GBA1, and the genes that share their regions |

- A module whose own gate fails writes `not_assessed` with the cause `gate_failed`, and stops nothing.
- A module that the science profile switches off, or whose files the bundle lacks, does not run. Its result is then in `unassessed/`, with the cause `switched_off`, and the report gives the reason.
- A module that crashes stops the integration, and so the review of the sample.
- The gates do not read these results, and no flag comes from them.

## Annotation

It runs [without a network](../../composites/gwflow-ont-annotation#offline), and reads only the last callset, the referral, and files of the reference bundle.

- **The rank is an order for reading, and no classification.** Nothing is removed: a frequent variant and one with `check` only have a later place. **Nobody has tested the points yet**, and no real sample was ranked. See [what a reader may conclude](../../types/gwflow-ont-ranked-candidates/README.md#what-a-reader-may-conclude).
- **The review page shows the first candidates of each kind, and `candidates.tsv` has all of them.** The report has only what the reviewers signed, and never a rank.
- VEP and the comparison with collections of variants run. The [science profile](#science-profile) switches AnnotSV, Exomiser, and SvAnna off, because their licenses do not clearly allow our use. `ranking.json` gives this reason.
- A tool whose files the bundle lacks does not run either, and `ranking.json` names the missing file. The bundle can lack all of these files. Without a collection of variants, no candidate has a frequency.
- **To correct the symptoms or the gene panel, change `referral` of the sample in `run.json`**, and in the delivery manifest too. The next `gwflow run` repeats only what depends on them: the ranking, Exomiser, SvAnna, and the review. Reads are not checked again.
- A tool that crashes stops the review of the sample, so nobody gets a ranking that silently lacks it.

## When a sample stops

Two gates judge each sample. A stop fails a job with a message that starts with `QUALITY STOP`. Nothing after it runs for that sample, and the other samples continue. Any other failure
is a technical one.

| Gate | Job | Verdict | It stops a sample if |
| --- | --- | --- | --- |
| [Alignment](../../composites/gwflow-ont-gated-alignment/README.md#checks) | `gate` of `align__S1.A3` | `S1/A3/verdict/verdict.json` | the reads or the alignment cannot be used, for example because of DNA of another person |
| [Variant calling](../../composites/gwflow-ont-gated-calls/README.md#checks) | `gate` of `calls__S1.A3` | `S1/A3/calls/verdict/verdict.json` | the calls cannot be from a usable human sample: no SNV at all or on one of chr1 to chr22, far too many, or an impossible ratio of transitions to transversions |

1. Read the verdict. It lists every metric with its value, limits, outcome, and what to do. The job log shows only a part, or nothing after the second gate, because other users can often read it.
2. If the first gate stopped the sample, more reads can save it. Add the new run to the delivery manifest, and run `validate` and `gwflow run` again.
3. If the second gate did, find the cause first, because another run of the same library can have the same fault. All callsets are in the folders above, and `gwflow clean` keeps
   them. Read them together with the first verdict:
   - Too many variants, or a ratio near that of random errors: look at the read quality and the contamination, and at the basecall model of the run. Then sequence again, if needed
     with a new library.
   - A chromosome without any SNV: data were lost. The verdict says for each of DeepVariant and longcallD how many chromosomes are missing, and where to look.
     Compare the size of the delivered files with the sequencer, and look at the reads on that chromosome. Report it to whoever maintains the pipeline if the reads are there.
   - No variant at all: this is an error of the pipeline or of the reference bundle, and not of the sample. Report it to whoever maintains the pipeline, and leave the sample open.
4. Otherwise, close the sample in `run.json`. A new attempt with the same data ends the same way. **Nobody can turn a stop into a pass in a run directory.** The limits change only
   with a [release](#science-profile). Until then, a wrong stop means that the sample needs another way to a result, so report that too.

A **flag** does not stop a sample. The reviewers find the flags of all gates at the top of the [review page](#review-and-report), and the report shows them too. A check that could not run is a flag
too, for example because the reference bundle lacks its files. The names in the bundle are `contamination_ud`, `contamination_mu`, `contamination_bed`, and `depth_regions`. A sample
is not a flag because its identity was not verified, as that holds for every sample.

- An abnormal karyotype is a flag. So is one that is not clear, because a number of copies lies between two whole numbers, or a part of a chromosome differs from the rest. The pipeline never picks
  the nearest normal karyotype. The verdict has the copies of every chromosome.
- **Related parents and ancestry can cause a flag of the second gate.** They change the ratio of heterozygous to homozygous variants, and the number of variants. This is a finding about the
  family, so handle the verdict like the referral. The [table of causes](../../composites/gwflow-ont-gated-calls/README.md#what-else-can-cause-a-value) lists the others.
- **If the karyotype is not clear, the second gate cannot compare it with chrX**, and says so. The heterozygosity of chrX is still in the verdict. DeepVariant then calls chrX and chrY with two copies.
- The second gate has no limit for a low number of variants, because that depends on the depth. A chromosome that lost most of its variants, but not all, passes.

**The folders of a delivery are visible to other users of a compute node** while the intake Task runs, because gwflow passes the folder of every input
file to Apptainer as an argument. MinKNOW's [default folders](https://software-docs.nanoporetech.com/output-specifications/latest/minknow/output_structure/)
contain the sample ID. Deliver to folders without it if other users must not see it. No other command line
of the pipeline holds the sample ID.

## When a release counts as accepted

`release` in the [site profile](#site-profile) names the [release manifest](../../types/gwflow-ont-release-manifest). It has two uses.

**It says which reference bundle the release expects.** A run is refused if the site profile names another bundle, or one with the same name and other files or basecall models. The
message names both. A manifest that cannot be read also stops the run. A development checkout has no release, so it can use every bundle, and its reports always have the mark.

**It can hold an [acceptance record](../../types/gwflow-ont-release-manifest/README.md#acceptance-record).** A person adds it with [gwflow-ont-acceptance](../../tools/gwflow-ont-acceptance/README.md#accept-a-release).
The report loses the mark "Not validated for clinical use" only if all of this is true:

1. The record says `accepted`, and is for this version of the pipeline, the science profile, and the reference bundle.
2. The manifest has not changed since it was accepted.
3. Python imports the code of the release. For every package of this repository, gwflow, and gwf, the files that Python would import are compared with the manifest. Every loaded package
   has to come from the environment itself. So an edited file, a development copy, `PYTHONPATH`, and the user's own site-packages all bring the mark back.
4. Conda installed exactly the packages in the manifest.
5. The run uses no local images.

The mark then stays only for the classes of variants that the record names as not claimable, in every section and on every page. If the record claims no class, the whole mark stays.

Otherwise, the operator reads the reason on the error output, and the report has it too. The comparison runs only if the record itself is good. It adds about 50 ms to every gwflow command on a local disk, where a plan for one sample takes 0.3 seconds.

**This protects against accidents, not against a person.** Whoever can write to the environment can also change the check, and whoever can write to the manifest can add a record. So keep both,
and `workflow.py`, where only the people in charge can write. The check does not see:

- a change inside the Python interpreter, a compiled library, or another Python package, such as click, that is still at its place in the environment;
- `workflow.py` itself, which can pass other values to the pipeline;
- the Apptainer of the cluster. The manifest names the version of the machine that made the release;
- the environment of a job. gwflow starts jobs with the same Python, but a job can start much later than the plan.

**A gwflow from `./dev gwflow` never counts**, because the release has the published gwflow from the lock. The two have the same version number.

### What must be decided before a report can lose its mark

Images are only local files so far, so at present every report has the mark, also with a good acceptance record. **Nobody has decided yet** which images can count:

| Choice | What it needs | Cost |
| --- | --- | --- |
| Images from a registry | A registry, the names in it, and somebody who may publish there. Each package then names its image in `image-manifest.json`, which is part of the accepted code. The site profile names no local images. `./dev release` would have to compare the published image with the SIF that it records, which it does not do yet. | A download for each image |
| Local images with a checksum | The checks below, which do not exist yet, and a directory that only the people in charge can write to | About 5 seconds for every gwflow command, and more on a shared file system |

The accepted release also needs the gwflow that will run in production. See [how a fixed gwflow gets into a release](../../types/gwflow-ont-release-manifest/README.md#how-a-fixed-gwflow-gets-into-a-release).

Before a local image can count as the accepted one, a run would have to check that:

- every stage names an image, and its SHA-256 is `sif_sha256` of the package that the stage uses, in the accepted manifest;
- nobody replaces the file between the plan and the end of the last job. gwflow notices another size or modification time, but does not read the content.

gwflow loads `workflow.py` on every command, so the checksums cost their time on each one. The image of DeepVariant has 2.0 GB and takes 2.4 seconds, and the 14 images of production without that of LongPhase have
5.0 GB and take 5 seconds. These times are from a workstation with the files in memory. A shared file system will be slower. Remembering a checksum by path, size, and modification time
avoids this, but then only as sure as these three. `./dev release` puts the SIF files beside the manifest, so a protected directory with both would be the simplest start.

## Site profile

[site.toml](example/site.toml) holds what differs between clusters. It cannot change a parameter of the science profile.

| Table | Content |
| --- | --- |
| `workflow` | The arguments of gwflow's `Workflow`: storage roots, and the defaults of all jobs, such as `queue` (the partition) and `account` |
| `reference` | `bundle`, the manifest of the reference bundle. Use the one that `validate` used. A relative path starts at the run directory. For the stage `sv`, it must have `tandem_repeats_bed` and `minigraph_gfa`. The stage `backbone` needs the first one too, a [pangenome graph](../gwflow-ont-reference/README.md#add-a-pangenome-graph) with its indexes (`vg_graph`, `vg_distances`, `vg_minimizers`, and `vg_zipcodes`), and `par_regions` if the reference has chrX or chrY. The stage `phase` needs `genes_gff3`. The module `mitoscope` runs only with `mitoscope_fasta`, `mitoscope_kmers_pre`, and `mitoscope_kmers_suf`, `parakit` only with `parakit_graph`, `parakit_nodes`, `parakit_config`, and `parakit_clinvar`, and `locityper` only with a [panel](../gwflow-ont-reference/README.md#add-a-locus-panel). The stage `annotation` can use [these files](../../composites/gwflow-ont-annotation#inputs), and runs without any of them. |
| `release` | `manifest`, the manifest of the pipeline release. It is optional. With it, [the run needs the bundle of that release](#when-a-release-counts-as-accepted). |
| `resources` | Cores, memory, and walltime of every stage, and of each Task within `align`, `sv`, `cnv`, `calls`, `backbone`, `modules`, `family`, and `annotation`. More memory or time keeps finished results. Another number of cores computes the stage again, with everything after it. |
| `images` | Local images by stage, and by Task within `align`, `sv`, `cnv`, `calls`, `backbone`, `modules`, `family`, and `annotation`, for development builds without published images |

## Science profile

The parameters that decide results, such as the read-quality cut-off, are in [gwflow-ont-science-profile](../../types/gwflow-ont-science-profile), which the benchmark uses too.
They change only with a release, and a run directory cannot override them.

- The verdict of a sample marks the checks that use a value which the benchmark has not validated. So far, all limits of both gates and all values of longcallD and of
  the stages `sv`, `cnv`, `backbone`, `phase`, `modules`, `integration`, `family`, and `annotation` are provisional.
- **That DeepVariant and longcallD make different mistakes is an assumption.** It decides which small variants pass. `deepvariant_error_mode` in the table `backbone` takes it back.
- **That the genotype on the pangenome graph is independent of the callers is an assumption too.** It lets calls of one caller pass, and settles conflicts. `graph_error_mode` takes it back.
- `min_reads` in the table `backbone` is the depth that the second look needs at a call. It settles little in a sample with a depth of 10 or less.
- `max_regions` limits the cost of the second look. Nobody has counted the regions of a real sample yet. If most samples have more, the flag says nothing, and the benchmark must change the value.
- The model of a caller is not in the profile. The reference bundle names it for each basecall model, in `caller_models`. Production refuses a bundle that names none.
- **cuteSV, SVPG, and longcallD need a fixed number of supporting reads**, so these values fit only some depths. They are the defaults of the tools, until a depth is chosen. Sniffles2 finds the number from the depth.
- `tiers` in the table `phase` keeps the variants that need a person out of the phase, because a wrong variant can join two blocks in the wrong order. So a variant with `check` never has a phase.
- `with_spectre` in the table `cnv` switches Spectre on. It is off, because its license is not cleared for clinical use. The plan is complete without it, and the CNV callset says that Spectre did not run. If
  you switch it on, Spectre uses the small variants of DeepVariant.

- **`confirm` in the table `integration` has the rules by which another method has to confirm a result.** The first one applies to everything, because nothing is validated yet. The comments there say what to change once a class of variants is validated.
- A place is callable for `integration` from the same quality on as for the second gate: `min_callable_genotype_quality` in the table `calls_gate`.
- **The limits in the table `family.check` decide whether the samples of a family fit together, and nobody has tried them on reads of a real family.** That needs a family with known parents at several depths. See [gwflow-ont-inheritance](../../tools/gwflow-ont-inheritance/README.md#do-the-samples-fit-together).
- `with_locityper`, `with_parakit`, `with_mitoscope`, `with_homozygosity`, `with_repeats`, `with_severus`, and `with_modkit` in the table `modules` switch a module on or off.
- **`with_modkit` is off, because the license of modkit allows its use for research only.** The plan is complete without it, and the report says that nobody assessed the methylation.
- **`loci` in the table of `repeats` is empty until the laboratory has chosen the repeats.** Until then, no repeat is looked at, and the report says so. Three entries of STRchive v2.31.0 give everybody a finding, see
  [gwflow-ont-repeats](../../tools/gwflow-ont-repeats).

- `with_vep`, `with_known_variants`, `with_annotsv`, `with_exomiser`, and `with_svanna` in the table `annotation` switch a tool on or off. **The last three are off, because of their licenses.** The comments there have the sentences. The points of each reason are in the table of `candidate_ranking`.

## Test a checkout

Run `./dev check gwflow-ont-production` from the repository root. The tests use synthetic reads. Most of them only plan Tasks. One runs the
pipeline from `validate` to the callers with the real tools and this science profile, on three invented samples. Only DeepVariant has a [stand-in](../../tools/gwflow-ont-deepvariant/README.md#test-a-checkout). See the repository's [contributor instructions](../../../AGENTS.md).
