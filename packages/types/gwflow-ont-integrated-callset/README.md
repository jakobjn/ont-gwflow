# gwflow-ont-integrated-callset

The last word about one sample: everything that was found, how sure it is, and where nobody looked. It needs only Python, and has no Tasks. [gwflow-ont-integration](../../tools/gwflow-ont-integration)
writes the files.

Annotation, ranking, the family comparison, the report, and the reviewers read these files, and no earlier callset. Production has them for a sample only if every caller and every module succeeded, and never for
a sample that a gate stopped.

| Field of `IntegratedCallset` | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `integrated.vcf.gz` | [Every variant](#the-variants), once for each way in which it was found |
| `findings` | `findings.json` | [What each module says](#the-findings), the rules for confirmation, and the copies of each chromosome. Its JSON Schema is `FINDINGS_SCHEMA`, version 1. |
| `unanswered`, `unanswered_tbi` | `unanswered.bed.gz` | [Every place without an answer](#where-nobody-can-answer), with the reason |
| `callable`, `callable_tbi` | `callable.bed.gz` | Where a missing small variant means that there is none |
| `genes` | `genes.tsv` | [One line for each gene](#was-this-gene-looked-at): whether it was looked at |

The names below are also in Python, each with its meaning, so that nobody has to write them again: `CLASSES`, `ZYGOSITIES`, `WHY_CHECK`, `MODULE_ANSWERS`, `QUESTIONS`, `REASONS`, `INFO`, `GENE_COLUMNS`, and
`UNANSWERED_COLUMNS`.

**All of these files hold findings.** Never write their content or the karyotype to a job log or into a command, and start each script with `umask o=`. The sample ID is a pseudonym. It can be in a command, but not in a job log.

## The variants

One VCF file with one sample. It has every record of the phased callset, every mosaic record, and the variants that only a module found. No record is ever dropped or merged into another one.

### Whether it can be believed

| `FILTER` | Meaning |
| --- | --- |
| `PASS` | Two independent kinds of evidence, and nothing contradicts it: no caller, no module, no number of copies, and no deletion |
| `check` | Everything else. A person has to look at it. `WHY_CHECK` has every reason. |
| `MOSAIC;check` | A call of longcallD in only a part of the cells. It is never `PASS`. |

`check` is not a filter that removes something. Show these calls too, with their reasons.

| `WHY_CHECK` | Meaning |
| --- | --- |
| `one_error_mode` | There is only one independent kind of evidence. |
| `conflict`, `not_compared` | The callers contradict each other about this event, or could not be compared there. |
| `mosaic` | Only a part of the cells has it, and only one caller looks for such variants. |
| `copies` | The genotype does not fit the number of copies that the karyotype gives. |
| `calls_against` | For a deletion: too many small variants inside do not fit into it. `CALLS_AGAINST` and `CALLS_FOR` have the numbers. |
| `deletion` | The genotype does not fit a deletion that passes and contains the place. |
| `module` | A module decides about this place, and did not find this variant, or gave no answer. `MODULES` says which. The callers of the whole genome are known to be wrong there. |
| `never_assessed` | This pipeline cannot judge the place in any sample, such as SMN1, PMS2, and GBA1 with the genes that have a copy there. |
| `module_only` | Only a module has it. |

A module never makes a call pass, because no module has been validated yet. If it finds the same variant, the call keeps the tier that it has without the module.

### What it is

| `INFO` | Content |
| --- | --- |
| `CLASS` | `small` (fewer than 50 bases), `structural`, or `copy_number` (from the read depth, with approximate ends). Every record has it. A mosaic variant has the class of its size. |
| `EXPECTED_COPIES` | The copies of this place by the karyotype: a number, `unclear`, or `many` for chrM. Every record has it. A deletion or a duplication does not change it. |
| `ZYGOSITY` | See [below](#the-genotype). Every record has it. **Use it instead of the genotype.** |
| `SHARE` | The share of the molecules of chrM with the variant, from 0 to 1 |
| `IN_DELETION`, `IN_DUPLICATION` | The records of deletions and duplications that contain the whole variant, by their ID, whatever their tier |
| `CALLS_AGAINST`, `CALLS_FOR` | For a deletion that leaves one copy or none: how many small variants inside do not fit into it, and how many do. Only those count that would pass without it. Where one copy is left, a heterozygous variant does not fit. Where none is left, nothing does. |
| `WHY_CHECK` | The reasons for the tier `check`. A `PASS` record has none. |
| `MODULES` | What each module that decides about this place says, as `MODULE/LOCUS/ANSWER` |
| `FINDINGS` | The findings of modules about this variant, by their ID in `findings.json` |
| `CONFIRM` | The names of the [rules](#another-method-has-to-confirm-it) that apply |

The other fields are those of the earlier steps, and the header describes them: `CALLERS`, `ERROR_MODES`, `MERGE`, `GENOTYPES`, `SAME_EVENT`, `COPIES`, `UNPHASED`, `PHASE_VOTES`, and more.

- **One event can have several records.** A deletion that the reads show and the read depth too has a `structural` and a `copy_number` record. `SAME_EVENT` links them in both directions. They stay apart, because their
  ends differ. Count or report such an event once.
- A structural variant has `SVTYPE`, and all except an insertion and a breakend have `END`. Most deletions and insertions have their sequence as alleles, and the others are `<DEL>`, `<DUP>`, or `<INV>`. A breakend has its other side in `ALT`.
- An insertion with `DUPLICATED` is a second copy of the bases beside it, from the first to the last of these two positions. **Treat it as a duplication of them.** `IN_DUPLICATION` of the variants there names it.
- A `copy_number` record has no genotype, and neither has one that only a module found. `COPIES` has what each caller of copy-number variants measured. A record that only a module found has no `ERROR_MODES` and no `MERGE`.
- `MODULES` can be there without the reason `module`: for a variant that contains the whole locus of the module, with both ends far away from it.

### The genotype

`GT` has as many alleles as the karyotype has copies. A dot is an allele that nobody states.

| Copies | What the callers write | `GT` here | `ZYGOSITY` |
| --- | --- | --- | --- |
| 2 | `0/1`, `./1` | The same, or `0\|1` with its `PS` | `heterozygous` |
| 2 | `1/1` | `1/1` | `homozygous`, or `hemizygous` in a deletion of one copy |
| 1, such as chrX and chrY of a man outside of the pseudoautosomal regions | `1`, `1/1` | `1` | `hemizygous` |
| 1 | `0/1`, `./1` | `0/1`, `./1` | `contradiction`, with the tier `check` |
| 3 | `0/1`, `./1` | `0/1/.`, `./1/.`, because nobody knows whether one or two copies have it | `heterozygous` |
| 3 | `1/1` | `1/1/1` | `homozygous` |
| 0, such as chrY of a woman | Anything | The same | `contradiction`, with the tier `check` |
| `unclear` | `1/1` or `1`, by every caller in `GENOTYPES` | The same | `no_other_allele` |
| `unclear` | Anything else | The same | `unknown` |
| Any | `./.` | The same | `unknown` |

- **A heterozygous call on one copy** is a mosaic variant, or reads from another place, or an error. Nobody can tell which, so the genotype stays as the callers wrote it.
- **`PS` is there only if there are two copies.** Both the phase and the callers assume two.
- The genotypes are for the karyotype alone. **A deletion never changes a genotype**, because the deletion itself can be wrong. It changes `ZYGOSITY`: a variant that seems to be on both copies is
  `hemizygous` inside a deletion of one copy that passes, and `homozygous_or_hemizygous` inside one with the tier `check`. The tier is the one in this callset. A small variant that is on some of the reads there, and not on others, is a `contradiction`.
- `mitochondrial` stands for chrM. Read `SHARE` there.
- `GENOTYPES` still has what each caller wrote.

## The findings

`findings.json` has the result of every module of the sample, also of those that did not run. [gwflow-ont-module-result](../gwflow-ont-module-result) explains `state`, `not_assessed`, `finding`, and `measurements`. New here:

- **`decides`** of a locus names the classes about which the module has the last word in the `regions` of the locus. It is empty if the module only adds information, such as a long stretch in which both copies are the same.
- **`id`** of a finding is `MODULE/LOCUS/NUMBER`, `records` has the variants in the callset that it is about, and `confirm` the rules that apply to it. A finding without records is no variant: the length of a repeat, the haplotypes of an HLA gene, methylation, or
  long equal stretches. Such a finding is nowhere else, so read this file too.
- `copies` has the number of copies of each chromosome, or null if it is unclear.
- `callers_not_run` has the callers that gave no answer, with the reason.
- **Whoever shows a finding must also show the `limitations` of its module.** Some findings also concern the family.

## Where nobody can answer

`unanswered.bed.gz` has the columns `contig`, `start`, `end`, `question`, `reason`, `source`, and `text`. Lines can overlap, because a place can have several reasons, and several questions.

| `question` | Meaning |
| --- | --- |
| `small`, `structural`, `copy_number` | Whether there is such a variant |
| `phase` | Which variants are on the same copy |
| `copies` | How many copies there are |
| The name of a module | What only this module asks, such as `homozygosity` |

| `reason` | Meaning |
| --- | --- |
| `no_usable_reads` | DeepVariant has no read there that it can use. **This does not show a deletion of both copies.** Either no read covers the place, or each one fits another place equally well (mapping quality 0). The files cannot tell these two apart. |
| `low_quality` | DeepVariant is not sure whether the sample is like the reference there. |
| `no_sequence` | The reference has no known bases there. |
| `no_caller`, `not_measured` | No caller of such variants works on this contig, or nobody measured whether reads cover it. |
| `not_judged` | No caller of copy-number variants judged it. `text` has the reason of each. |
| `conflict`, `not_compared` | The callers contradict each other, or could not be compared, and nothing settles it. |
| `no_copy` | The karyotype has no copy of this chromosome. |
| `copies_unclear`, `not_two_copies` | The number of copies is unclear, or there are not two, which the phase needs. |
| `no_block` | It is outside of the phase blocks. |
| `module_not_assessed` | A module decides about it, or is the only one that asks, and gave no answer in this sample. |
| `never_assessed` | This pipeline cannot judge it in any sample. |

**What you may conclude if a place has no variant of a class:**

- With a line for this question: nothing. The reason says why.
- Without one: the callers looked, and found nothing. For small variants, this is what `callable.bed.gz` holds, the same thing the other way round. For structural variants, it only means that there are reads. See `limitations` in `findings.json`.
- **On the only copy of chrX or chrY, this says less.** DeepVariant leaves out a small variant there that fewer than about 70% of the reads have. That is so for a variant in a part of the cells. It can also be so for an insertion or
  a deletion in a long run of one base, where many reads have errors. A substitution in every cell is far above this limit.

`source` names who says so, such as `deepvariant`, `karyotype`, or `parakit/known_variants`, and `text` is a sentence for a reader.

## Was this gene looked at?

`genes.tsv` has a line for each gene of the annotation, whether there is something to tell or not.

| Columns | Content |
| --- | --- |
| `contig`, `start`, `end`, `gene_id`, `gene_name`, `gene_type` | The gene, with positions as in BED |
| `copies` | As `EXPECTED_COPIES`. A gene with a part in a pseudoautosomal region is `unclear` if the number differs there. |
| `small`, `structural`, `copy_number` | `yes`, `partly`, or `no`: whether all, some, or none of its bases have an answer to this question |
| `small_share`, `structural_share`, `copy_number_share` | The share of its bases with an answer. A gene with a share below 1 is never `yes`. |
| `small_exon_share` | The same for the bases of its exons, or `.` if the annotation has none |
| `small_reasons`, `structural_reasons`, `copy_number_reasons` | The reasons for the rest, or `.` |
| `phase` | `complete`, `partial`, `none`, `nothing_to_phase`, or `not_two_copies`, as in [gwflow-ont-longphase](../../tools/gwflow-ont-longphase) |
| `phase_weakest_link`, `phase_no_genotype` | The weakest link of the phase in the gene, and the number of variants without a genotype that a phase could use |
| `modules` | What each module says that names this gene or decides about a part of it, as `MODULE/LOCUS/STATE`, or `.` |

`yes` means that the gene was looked at, and not that nothing was found. A list is separated by commas.

## Another method has to confirm it

The rules belong to the laboratory. They are in the science profile, and each has a name, a reason, and conditions. `CONFIRM` of a record and `confirm` of a finding have the names of every rule that applies. The reasons are in `confirmation_rules` of `findings.json`,
and as lines `##CONFIRM=<ID=…,Description="…">` in the header of the VCF. So whoever shows the mark can also say why it is there. A record without `CONFIRM` meets no rule. That says nothing about how good it is.

## Test a checkout

Run `./dev check gwflow-ont-integrated-callset` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
