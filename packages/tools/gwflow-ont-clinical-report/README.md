# gwflow-ont-clinical-report

Writes two documents about one sample. The **review bundle** is for the two people who decide. The **report** is for the clinician who asked, and says only what these two signed. It is a Python program of this package, with samtools and htslib 1.25.

See the [review page](docs/example/review.html), the [signed record](docs/example/signed-review.json), and the [report](docs/example/report.html) of an invented sample.

| Name | What it does |
| --- | --- |
| `review_bundle(sample=, runs=, results=, verdicts=, referral=, genome=, parameters=, parents=, resources=, image=)` | Retains the files of the [review bundle](#the-review-bundle) |
| `clinical_report(review=, unsigned=, facts=, results=, verdicts=, parameters=, resources=, image=)` | Retains `report.html`, which needs no other file and no network, and `versions.json` |
| `Genome`, `Alignment`, `SignedReview` | The reference with its genes, the reads of a parent, and the signed record with what the run manifest says of the sample |
| `ReviewParameters`, `ReportParameters`, `PageLimits`, `Release`, `Acceptance` | What the documents say besides the results, and how much the page shows |

Results have names such as `align/verdict`: the stage, and the output of its Task. `NEEDED` has the names that every review needs. A result with a name that ends in `versions` is for the list of tools.
The [guide for the operator](../../pipelines/gwflow-ont-production/docs/operating.md#review-and-report) shows the whole procedure.

## The review bundle

| File | Content |
| --- | --- |
| `review.html` | The page to start with. It says first what can change a decision: contradictions, flags, the entries that need a decision, the identity, the depth, the consents, and what did not run. |
| `candidates.tsv` | **Every** candidate, in the order of the ranks, with its groups, its place for IGV, and its entry for the review record |
| `session.xml` | The session for IGV. Every path in it is relative, so the directory still works after somebody copied it. |
| `reads.bam` | The reads at the shown places, with everything that the alignment has about them |
| `mother.bam`, `father.bam` | The same places in the parents, if they are given. [They say less about each read](#what-the-reads-of-a-parent-say). |
| `reference.fa.gz` | Every contig in its full length, with bases only at the shown places, and N elsewhere. So IGV needs no network, and every position is right. |
| `calls.vcf.gz`, `genes.gff3` | The variants and the genes at the shown places |
| `unsigned.json` | The [review record](../../types/gwflow-ont-review-record/README.md#review-record) without what the reviewers add |
| `facts.json` | What both documents say about the sample besides its variants. The record has its checksum. |

**What the page shows.** A sample can have tens of thousands of candidates, and their points are not validated. So the page has groups, says how many candidates each of them has, and names the rule for finding the others in `candidates.tsv`.
A group in the first row is always complete.

| Groups | Shown |
| --- | --- |
| A finding of a special analysis, ClinVar with "pathogenic" or a conflict, a contradiction between the reads and the parents | All |
| Can be new, both copies of a gene hit, a pair with an unknown phase, one hit in a recessive gene, a gene of the panel, a gene with an HPO term, a structural variant, not sure (`check`), an effect that nobody knows | The first `of_group` by rank |
| All candidates | The first `best` by rank |

A shown candidate brings the other ones of its pair with it. A special analysis with more than 20 findings, such as the rearrangements of Severus, gets one table instead of a card for each.

**The reads.** `flank_bases` are cut out on both sides of a place. A variant longer than `whole_bases` has only its two ends there, and a junction has both of its places. With parents, the first `new_variants` of the variants that can be new and
the first 50 joint calls without a record are there too, although most of them are no candidates. For everything else that the page does not show, open the results `haplotag/bam` and `annotation/variants` of the sample in IGV.

### What the reads of a parent say

- **Only five tags stay:** `HP`, `PS`, `NM`, `MD`, and `SA`, for the copy, the differences from the reference, and the other parts of a split read. The header has only the contigs. So neither the name of the parent's sample
  nor the flow cell, time, pore, or barcode is there, and the modified bases are not there either.
- **The names of the reads stay,** because IGV needs them to join the parts of a split read. They are random IDs from the sequencer (UUIDs), and say nothing about the person. Whoever has the raw data can find the same IDs there.
- **If the laboratory withholds the comparison, the files have no reads,** and the page says so. They still exist, because gwflow has to know the names of all files before the comparison runs.

### What the reviewers decide

**Two kinds of entries need a decision.** They are an unusual or unclear number of chromosomes, and every candidate that ClinVar has as pathogenic or likely pathogenic. The page lists them, and `page.must_decide` in the record has their IDs. The reviewers report each, or leave it out with the reason as its comment.
Without that, there is no report, and the message says only how many are open.

**An unusual number of chromosomes is a finding like any other.** The report shows it only if the reviewers report it. Otherwise it says the same words as for every other sample: the checks of the chromosomes are not in its table, a place that nobody judged because of the number has no reason, and a reason that
is only about such a chromosome is not there. **Two things can still be a hint:** the name of such a place, and the number of copies beside a variant that the reviewers report on that chromosome. The page says so.

**Consent.** If the patient has not agreed to findings beside the question, the page marks each candidate that touches no gene of the panel and of the HPO terms. It decides nothing. The reviewers state `about_question` for each entry, and an entry with false does not count without the consent.
The page shows the consent of each parent, and the report names a parent at an entry only if the reviewers wrote `name_parents`. A pair of variants names the parents only if both entries say so.

## The report

| Section | Content |
| --- | --- |
| Question and answer | The referral, the conclusion of the reviewers, what the report has, and what it means that nothing else is there: the genes of the panel that were not looked at, the validation, the identity, the depth, and what did not run |
| What was found | A card for each reported variant or finding, first with the comment of the reviewers. It says whether the variant is sure, and whether the laboratory validated its class. |
| What was not looked at, and what can be missed | Each gene of the panel with a gap, each kind of variant, each special analysis, and each place without an answer, with the reason |
| Quality of the sample | Every check of every gate, first the flags and the checks that were not assessed. What is about the number of chromosomes is not there, and a sentence says so. |
| How the results were made | Releases, validated performance, runs, databases with their license marks, and tools |
| Review | Who signed, as the record says |

Every number and every name comes from the results, and not from the record. **The job refuses a record** if a result, `facts.json`, `quality`, or `page` changed after the signatures, if a verdict says stop, if there is no conclusion or only one person signed, if an entry differs from the callset or from the finding, if something beside the question is reported without the consent of the patient, and if an entry that needs a decision has none.
A message names a result or the number of an entry, but never a person or a finding, because other users can often read job logs. The other messages stay in `messages.log` in the work directory.

**A second variant in a gene.** If two reported variants are in a gene and the ranking did not compare them, each card names the other one. That happens if the ranking left one out as frequent, or if a reviewer wrote its entry by hand. Only if no other reported entry is in the gene, the report says that one variant was found.

**The class of a variant.** The report looks for the key of its class in the acceptance record. A key that is not in this table is shown with its title, but no variant belongs to it.

| Key | Variants |
| --- | --- |
| `snv`, `indel` | Changes of a single base, and other changes of fewer than 50 bases |
| `deletion`, `insertion`, `duplication`, `inversion`, `translocation` | Structural variants by their type. `translocation` is every junction of two places. |
| `copy_number` | Large deletions and duplications that only the read depth shows |
| `mosaic`, `mitochondrial` | Every variant with the filter `MOSAIC`, and every variant of chrM |
| `repeat_expansion` | Findings of the module `repeats`. A finding of another module has the name of its module as the key. |

A call with the filter `check` is outside of every validation, because the criteria can be for calls that pass.

## Rules that hold for both documents

- **Mark.** Without an `Acceptance`, "Not validated for clinical use" is in the title, in every section with its reason, on every printed page, and in the session. With one, the mark stays for the classes that cannot be claimed. No parameter turns this off, and a new section gets it by itself from `Page.section`.
- **Text from outside.** The documents are built as trees and escaped when they are written, so no text can change their structure. A text that a spreadsheet would run as a formula gets an apostrophe in `candidates.tsv`. A character that nobody can see is shown as `�`.
- **Names stay whole.** Only a word of more than 30 characters can break over two lines, because half of `TBC1D24` is another gene.
- **No network.** A page has no script and no address, and its content security policy forbids to load anything.
- **Privacy.** Only the account that ran the pipeline can read the files, so somebody has to [copy them](../../pipelines/gwflow-ont-production/docs/operating.md#review-and-report) for the reviewers and the clinician. What people wrote reaches a job in files, and never in its command.
- **Same inputs, same bytes.**

## What was tried

- The commands ran in the image, with samtools and htslib 1.25, on invented samples: an ordinary one with its parents, one without a candidate, one with 300 rearrangements and long names, and one whose texts try to be markup, formulas, and paths.
- samtools and tabix opened every file of the bundle. **IGV 2.19.9 opened the session** of a copied directory without a network, also the one with the hostile texts, and showed the variants, the genes, the reads of all three people, and two places side by side.
  Without a network, IGV stops at a message about its genome server until somebody presses OK, and at another one about an address of Google. The test went around the second one with a local file. An `index` in the session would not work after a copy, because IGV looks for it from where it was started. So the session names no index, and IGV finds the one beside the file.
- Chromium printed both documents of each sample to PDF. No name was broken, and nothing was outside of a page.
- **Size:** With 50,000 candidates, a callset of 5 million records, and a reference of 3.1 billion bases, the bundle took 20 seconds and 121 MB of memory, and the report 1 second and 104 MB. `candidates.tsv` then had 25 MB, and `review.html` 108 KB.
  Two things were not measured, because no real alignment was there. The review also reads the whole alignment once for its checksum, at the speed of the disk. And the reads at one place take about 1 MB for each person at a depth of 38,
  so expect a few hundred MB, and more for a sample with hundreds of rearrangements or with a candidate on chrM.
- **No real sample was reviewed yet.**

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) writes the review bundle of a small invented sample. To get its report, copy `results/S1/review/unsigned.json` to `signed.json`, set
`sample_id` to `LAB-1`, copy an entry from the page, fill in the conclusion and both signatures, and run it again. With an acceptance record in [profile.toml](example/profile.toml), the mark
is gone. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-clinical-report` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

`tests/review_files.py` in the repository has the invented samples. If a page changes on purpose, write the documents in `docs/example` again, as the message of the failed test says.

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-clinical-report/images/runtime/envs/runtime
```
