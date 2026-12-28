# gwflow-ont-family-result

What the parents of a sample say about its variants: which parent each comes from, which can be new, and which copy each is on. It needs only Python, and has no Tasks. [gwflow-ont-inheritance](../../tools/gwflow-ont-inheritance)
writes the files.

There is a result only for a sample that is the proband of a family in the run manifest. A family has one or two parents.

| Field of `FamilyResult` | File | Content |
| --- | --- | --- |
| `family` | `family.json` | [The overview](#the-overview): whether each parent was compared, and why not, all numbers, and large parts of a chromosome without a copy of one parent. Its JSON Schema is `FAMILY_SCHEMA`, version 1. |
| `origins`, `origins_tbi` | `origins.vcf.gz` | [Every record of the integrated callset](#where-a-variant-comes-from), in the same order and with the same ID, and what the parents say about it |
| `new_variants` | `new_variants.tsv` | [The variants that neither parent was called with](#variants-that-can-be-new), with the reads of all three people |
| `joint_calls` | `joint_calls.tsv` | [The structural variants of the joint call](#the-joint-call-of-the-family) that the sample has |

`family` is always there. The other files are missing if no parent could be compared, for example because a quality gate stopped them.

**As long as a parent is not finished, there is no result at all**, and so no review and no report. Nobody can take "the parents were not analyzed yet" for "nothing was found". See [A parent who does not finish](#a-parent-who-does-not-finish).

**A second document is not a part of this result: `check.json`, with the schema `CHECK_SCHEMA`.** It says [whether the samples of the family fit together](#does-the-family-fit-together), and only the laboratory may see it.

The names below are also in Python, each with its meaning: `STATES`, `CAUSES`, `ORIGINS`, `ANSWERS`, `NOTES`, `COPY_BY`, `KINDS`, `INFO`, `NEW_COLUMNS`, and `JOINT_COLUMNS`.

**All of these files hold findings.** Never write their content to a job log, a file name, a message, or a command, and start each script with `umask o=`.

## What a reader may conclude

- **`new` is a candidate, and no proof.** It keeps its tier. **Nothing here changes a tier**, in either direction.
- **`new`, `maybe_parent`, and `not_known` are three different answers.** In the first one, each parent has reads that are like the reference there, and none that shows the variant. In the second one, at least one read of a parent shows it. In the third one, nobody can tell.
- **A parent with a few reads can have the variant in a part of the cells**, and then the next child can get it too. A few reads can also be errors, above all in a long run of one base. The numbers are always there, and no limit hides them.
- **Few reads can miss a variant.** One read like the reference is enough for `absent`, and no greater depth is required, so look at the numbers. `mother_chance_missed` is the chance that a mother with the variant on one of two copies shows it in none of these reads: 0.5 with one read, and 0.001 with ten. For a deletion or a duplication that is longer than the reads, it is higher, because more of the reads at its ends look normal.
- **A read that shows neither the variant nor the reference says nothing.** In a long run of one base, this can be most of them. They have a number of their own, and count for nothing.
- **`mother` and `father` rest on the calls of both parents.** A wrong call of the same kind in the sample and in a parent looks inherited. `PARENT_NOTES` says if the call of the parent has the tier `check`.
- **Two variants of one gene are on different copies if `COPY` differs**, and on the same copy if it is the same. This also holds across phase blocks. `COPY` is left out wherever this would not be true. See [below](#two-variants-in-one-gene).
- **Every answer about a parent is also a result of that parent.** Before you write about a parent in a report, look at `consent` of this parent in `family.json`, and follow the rules of your laboratory.
- **Whoever shows this result must also show `limitations`** of `family.json`.

## Where a variant comes from

`origins.vcf.gz` has no sample column. The contig, position, ID, alleles, and `FILTER` are those of the integrated callset. Every record has `ORIGIN`, `MOTHER`, and `FATHER`.

`ORIGIN` comes only from the calls of the three people, and from the reads where a call is missing. It does not use the phase. So a variant can be `inherited`, and `COPY` still says that it is on the copy from the father: both parents have it, and the variants beside it show whose copy it is on.

| `ORIGIN` | Meaning |
| --- | --- |
| `mother`, `father` | It is from this parent. The other one does not have it or gives no copy of this place. Or this one has it on every copy, and the sample has it on one of two. |
| `both` | The sample has it on both copies, and each parent has it. |
| `inherited` | At least one parent has it. Nobody can say from which of them it is, or whether both gave it: both have it, the other one could not be judged, or a few reads of the other one show it. With three copies, or in a duplication, one parent can have it on every copy and the other one can have given it too. |
| `half_explained` | The sample seems to have it on both copies, and only one parent has it. The other one was looked at. The second copy can be deleted, come from the same parent, be new, or be an error. |
| `new` | No parent who gives this place has it: each has reads that are like the reference there, and none that shows the variant. |
| `maybe_parent` | No parent was called with it, but at least one read of a parent shows it. |
| `not_known` | Nobody can tell, because at least one parent could not be judged there, and the other one does not have it. |

| `MOTHER`, `FATHER` | Meaning |
| --- | --- |
| `every_copy`, `some_copies`, `has` | This parent was called with it, on every copy, on some, or on an unknown number |
| `reads` | This parent was not called with it, but at least one read shows it. |
| `absent` | This parent was looked at, and does not have it. If the reads were counted, at least one is like the reference, and none shows the variant. For a small variant that the other parent has, nobody counted the reads, and only the calls and the callable places say so. |
| `not_known` | Nobody can say. `PARENT_NOTES` has the reason. |
| `no_copy` | This parent gives no copy of this place, such as a father to the chrX of his son. |
| `not_compared` | This parent was not compared at all, or the comparison is `withheld`. `family.json` has the reason. |

| Other `INFO` | Content |
| --- | --- |
| `PARENT_NOTES` | What to know about an answer, as `mother/check` |
| `CHILD_READS`, `MOTHER_READS`, `FATHER_READS` | Three numbers of reads that go across the whole place: those that show the variant, those that are like the reference, and the others. For a structural variant, a read can also go across only one end. They are there if the reads were counted: for `new`, `maybe_parent`, and `not_known`, for a parent who does not explain the second copy of `half_explained`, and for structural variants. |
| `MOTHER_SHARE` | On chrM, the share of the mother's molecules with the variant. `SHARE` of the integrated callset has that of the sample. The share can differ much between a mother and a child. |
| `COPY` | [The copy of the sample that has it](#two-variants-in-one-gene), by the parent who gave that copy: `mother`, `father`, or `both`. It is left out if nobody knows, and where the same value would not mean the same copy. |
| `COPY_BY`, `COPY_VOTES` | How we know: `genotypes`, `inside`, `karyotype`, `phase`, or `reads`. The votes are the variants beside it, or inside of a deletion, that speak for and against. |
| `RUN` | The length of the longest run of one base that an insertion or a deletion touches |
| `REPEAT` | It is in a tandem repeat of the reference. |
| `JOINT` | [The joint calls](#the-joint-call-of-the-family) for the same event |
| `SEGMENT` | [The segment](#large-parts-without-a-copy-of-one-parent) that it is in |

| Note | Meaning |
| --- | --- |
| `check` | The call of this parent has the tier `check`. |
| `other_form` | The callers wrote it in another way in this parent, and the sequence is the same. |
| `similar` | A structural or copy-number variant of the same type at about the same place with about the same length. It can be another one. An insertion and a duplication count as the same type if the insertion is in the bases that are there twice, because callers write one duplication in both ways. |
| `joint` | Only the joint call shows that this parent can have it, and the reads are those that Sniffles2 counted. If Sniffles2 has no such read, this proves nothing, so it is never the reason for `absent`. |
| `not_callable` | DeepVariant could not judge the place in this parent, or something else is not settled there. |
| `no_reads` | No read of this parent goes across the whole place and is like the reference. If there are others, they say nothing about the variant. |
| `not_judged` | No caller of copy-number variants judged the place in this parent. |
| `no_method` | No method here shows that a parent lacks such a variant. This is so if its record has neither bases nor a type that reads can show. |
| `deletion` | This parent has a deletion there. If the sample got that copy, its other copy looks like two, and a normal family looks like an error. |

- **The number of copies decides who gives a copy.** The only chrX of a son is from his mother, chrY from the father, and chrM from the mother. A pseudoautosomal region has a copy of each. If the karyotype of the sample is another one, or not clear, both parents count.
- **Variants are compared by their sequence, and not by how they are written.** Two calls are the same if both make the same sequence out of the reference, alone or with others beside them. If no call of a parent does, the reads decide.
- **On chrM, one wrong read among thousands makes `maybe_parent`.** Read the numbers there.

## Variants that can be new

`new_variants.tsv` has every record with the origin `new` or `maybe_parent`, one line each, with these columns:

- `id`, `contig`, `position`, `reference`, `alternative`, `why_check`, and `zygosity`: as in the integrated callset. An empty field is a dot.
- `kind` is `snv`, `indel`, `structural`, or `copy_number`, and `tier` is `PASS`, `check`, or `mosaic`.
- `origin`, `mother`, `father`, `parent_notes`, `run`, `repeat` (`yes` or `no`), `copy`, `copy_by`, `copy_votes`, and `joint`: as above.
- `child_reads_with`, `mother_reads_with`, and `father_reads_with`: the reads that show the variant.
- `child_reads_reference`, `mother_reads_reference`, and `father_reads_reference`: those that are like the reference.
- `child_reads_other`, `mother_reads_other`, and `father_reads_other`: those that show neither.
- `mother_chance_missed`, `father_chance_missed`: the chance that this parent has the variant on one of two copies, and that all reads like the reference are from the other copy. Reads that show neither do not count. It is a dot if a read shows the variant, because then nothing was missed.

**A child has about 80 new small variants outside of repeats, and this file can have thousands.** The others are errors of the reads or of the callers. They are not removed, because nobody can tell them apart. Instead, the file has groups in this order, and `new_variants.groups` of `family.json`
has the number in each: first `PASS` before `check` and `mosaic`, outside of repeats before inside, and `new` before `maybe_parent`. Inside of a group, those come first that a parent can hardly have. Each parent has a value for this, `chance_missed` or the share of the reads that show the variant, and the larger one decides. A parent with `no_copy` has none, so a father says nothing about the chrX of his son. Neither has one who was not compared. **This is only an order. No limit removes a variant.** **Read the groups at the top one by one, and look at the others only if they are in a gene that fits the referral.** `new_variants.expected` has the numbers from publications.

"Inside" is a tandem repeat, or a long run of one base. A real new variant can be there too, and in repeats this is frequent.

## Two variants in one gene

`COPY` says which parent gave the copy with the variant. It can join what the phase of the reads leaves open:

| `COPY` of the two | Conclusion |
| --- | --- |
| `mother` and `father` | They are on different copies. |
| The same parent | They are on the same copy. |
| `both`, for one of them | Every copy has that one. |
| One of them has none | Nobody knows. The phase block can still say it, if both are in the same one. |

**This holds because `COPY` is there only where the sample has one copy from each parent, or one copy in all.** Elsewhere, one parent can have given two different copies, and two variants from this parent can be on both of them:

| Place | `COPY` |
| --- | --- |
| Two copies by the karyotype: chr1 to chr22, the pseudoautosomal regions, and chrX of a sample with two chrX and no chrY | Yes |
| One copy by the karyotype, such as chrX and chrY of a man | Yes |
| Inside of a deletion | Yes. The deletion itself has the `COPY` that is missing, and a variant opposite to it the other one. |
| Three copies or more, or an `EXPECTED_COPIES` that is `unclear`, such as chr21 in trisomy 21, and chrX of XXX | Left out |
| chrX of XXY, although it has two copies | Left out, because both can be from the mother |
| Inside of a duplication, whatever its tier. The duplication itself has a `COPY`. | Left out |
| Inside of a `one_parent` [segment](#large-parts-without-a-copy-of-one-parent) | Left out, because both copies are from the same parent, and can differ |
| A variant on some reads only, where there is one copy (`contradiction`), and chrM | Left out |

A duplication that no caller found, or a copy from one parent that is shorter than a segment, is not known here. `limitations` says so.

`COPY_BY` says how sure this is. `genotypes` needs three correct genotypes. `phase` and `reads` also need a phase block that is correct at this place, and `COPY_VOTES` shows whether its other variants agree. `inside` is for a deletion: the variants inside of it show which parent's copy is left.

## Large parts without a copy of one parent

`segments` of `family.json` has each part of a chromosome at which the sample has nothing of one parent, although the family fits together everywhere else. **Each is a finding.**

| `kind` | Meaning |
| --- | --- |
| `one_parent` | The sample has two copies, and both seem to be from the other parent (uniparental disomy). The homozygosity module only sees the part in which these two copies are the same. |
| `missing_copy` | The sample has one copy of most of it. So it is a deletion or a missing chromosome, and says which parent's copy is left. |

Variants in there have `SEGMENT`. They look like errors, but they are not.

## The joint call of the family

Sniffles2 looks at the candidates of all people together, also at those that were too weak in one person alone. `joint_calls.tsv` has a line for each joint call that the sample has, with these columns. An empty field is a dot, such as each field of a parent who was not compared.

- `id`, `contig`, `position`, `end`, `type`, `length`, and `filter`: as Sniffles2 wrote them
- `child_genotype`, `mother_genotype`, and `father_genotype`: the genotypes of Sniffles2, which always assume two copies
- `child_reads_with`, `mother_reads_with`, and `father_reads_with`: the reads that show it
- `child_reads_without`, `mother_reads_without`, and `father_reads_without`: the reads across the place that do not show it
- `records`: the IDs of the records of the integrated callset for the same event

How to read it:

- **A joint call without a record is only here.** It has no tier, and counts as `check`. A person has to look at it.
- **It never replaces a record or its tier.**
- Joint calls that only a parent has are not here.

## The overview

`state` is one of these, and `text` has it as a sentence for the reader.

| `state` | Meaning |
| --- | --- |
| `compared` | At least one parent was compared. `parents` says which, and gives the reason for the other one. |
| `withheld` | The laboratory has to settle a question about the samples first. Every record has the origin `not_known`, `new_variants.tsv` is empty, and nothing else is in the result. The report must not say more than `text`. |
| `not_compared` | No parent was compared. Only `family.json` exists. |

| `cause` of a parent | Meaning |
| --- | --- |
| `not_listed` | The family in the run manifest has no such parent. |
| `closed` | The sample of this parent is closed in the run manifest. |
| `stopped` | It is closed, and a quality gate had stopped it. |

`consent` of each compared parent has `secondary_findings` from the run manifest: whether this parent wants to know about findings that do not concern the question of the referral. **This package decides nothing about it, and hides nothing because of it.** With an inherited variant or the length of a repeat, the result of a child can tell
that a healthy parent will get a disease. So the reviewers need to see the consent before they write about a parent.

`origins` has the number of records of each class, tier, and origin. They add up to the records of the integrated callset. `findings` has the findings of modules that are no variant, such as the length of a repeat, and whether the same module found something at the same place in each parent.

### A parent who does not finish

A sample waits for each parent whose sample is open in the run manifest. In the meantime, all of its own results are there, up to the integrated callset, but no family result, no ranking, no review, and no report.

| What happened to the parent | What the operator does |
| --- | --- |
| A quality gate stopped the sample. | Add reads for the parent, or close the sample of the parent. Then run the pipeline again. The sample goes on without this parent, and `cause` is `stopped`. |
| A job failed. | Fix the reason, and run the pipeline again. If it cannot be fixed, close the sample of the parent. `cause` is then `closed`. |
| The reads are not there yet. | Leave the family out of the run manifest for now, or wait. |

If the parent is analyzed later, open the sample and run again. The family result then changes, and an earlier review counts no longer.

## Mendelian errors

A Mendelian error is a genotype of the sample that its parents cannot have given. There are three places for them, because each reader needs another part:

| Place | Content | Reader |
| --- | --- | --- |
| `check.json` | The number of single-base variants at which a parent and the sample have no allele in common, and the number of all that could show it, for each parent and each chromosome | Only the laboratory. The share says whether the samples belong together. |
| `new`, `maybe_parent`, and `half_explained` in `origins.vcf.gz`, with their numbers in `origins` of `family.json` | Each single variant that the genotypes of the parents do not explain, with the reads | The reviewers |
| `segments` of `family.json` | Large parts of a chromosome in which nearly all of the errors point to the same parent | The reviewers, as a finding |

## Does the family fit together?

The pipeline does not check the identity of a sample, so `check.json` is the only place where a swapped sample or another biological parent becomes visible. **It is a flag for the laboratory and no verdict.** The cause can be a swap of tubes, a mixed sample, an adoption, a donor, or an error of the pipeline.

A parent and a child have one copy of every chromosome in common. So `check.json` divides the genome into parts, and counts those in which the two people cannot have a copy in common. A stranger has many of them, an uncle or an aunt about half as many, a brother or a sister about a quarter as many, and a parent nearly none.

| `outcome` | Meaning |
| --- | --- |
| `fits` | Each parent shares an allele with the child nearly everywhere. |
| `does_not_fit` | At least one pair does not, or two samples seem to be of one person, or the sex chromosomes do not fit the roles. **The result of the sample is then `withheld`**, for both parents, so that it does not show which one. |
| `not_checked` | There were too few variants, or the share of such parts is between that of a parent and that of a close relative. The comparison is shown, and `limitations` says that nobody could check whether the samples belong together. **This sentence is always the same**, so that it does not show which of the two reasons it was. |

- **Never put this file or its content into a report, a review bundle, or a message.** It is not a field of `FamilyResult`, so that nobody does it by accident.
- **With only one parent, nobody can see that the parent and the child were swapped**, because each has a copy of the other one. With both parents, this shows, because the other parent then looks like a stranger.
- One chromosome from a single parent does not count here. It is a [segment](#large-parts-without-a-copy-of-one-parent), and so a finding about the child.

## What this shows about the parents

The parents are other people. A reader of the result of the sample can see:

- for each variant that the sample has: whether each parent has it, on how many copies, with which tier `check`, and the numbers of reads
- `deletion` in `PARENT_NOTES`: that a parent has a deletion where the second copy of the sample is not explained
- for a finding such as a long repeat: whether the parent has a finding at the same place, without its length
- the reason why a parent was not compared, and the consent of a compared parent

It has no variant of a parent that the sample does not have, no number of such variants, no karyotype, and no key of a parent's sample. **The full joint call has the variants of all three people**, so it is not a part of this result.

## Test a checkout

Run `./dev check gwflow-ont-family-result` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
