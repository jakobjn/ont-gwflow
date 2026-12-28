# gwflow-ont-ranked-candidates

The variants and findings of one sample in the order in which a person should look at them, with every reason for each place. It needs only Python, and has no Tasks.
[gwflow-ont-candidate-ranking](../../tools/gwflow-ont-candidate-ranking) writes the files.

| Field of `RankedCandidates` | File | Content |
| --- | --- | --- |
| `candidates` | `candidates.jsonl` | [One JSON document per line for each candidate](#a-candidate), in the order of the rank. The JSON Schema of a line is `CANDIDATE_SCHEMA`. |
| `ranking` | `ranking.json` | [What the ranking used, and what it could not use](#what-the-ranking-could-not-use). Its JSON Schema is `RANKING_SCHEMA`, version 3. |
| `variants`, `variants_tbi` | `annotated.vcf.gz` | [Every record of the integrated callset](#every-other-call), also those that are no candidates |

The names below are also in Python, each with its meaning: `KINDS`, `RULES`, `TOOL_STATES`, `FREQUENCY_STATES`, `READS`, `UNITS`, `MATCHES`, `PARTNER_PHASES`, `NOT_RANKED`, `NOT_USED`, `TRANSCRIPT_CHOICES`, and `INFO`.

**All of these files hold findings, and `ranking.json` also has the HPO terms and the gene panel of the referral.** Never write their content to a job log or into a command, and start each script with `umask o=`.

## What a reader may conclude

- **The rank is an order for reading, and no classification.** It never says that a variant is pathogenic or benign. The points are provisional, and the laboratory has not validated them.
- **The list is long**, probably tens of thousands of candidates, because nothing is ever removed. Whoever shows only a part of it must say so. **A low rank is no reason to leave a candidate out.** A frequent variant can be the cause, such as a founder variant, and so can a variant with the tier `check`.
- **No candidate in a gene is no negative result.** `looked_at` of the gene, `gene_panel` in `ranking.json`, and `genes.tsv` of the integrated callset say whether anybody looked.
- **One hit in a recessive gene is a reason to look further.** [`one_hit`](#two-hits-in-one-gene) says where the second one could be.
- **A variant that no database has is not known to be rare.** The files of the databases do not say where their makers could look.
- **A finding of a module can be the diagnosis.** It has a place among the variants, and no annotation tool has seen it.
- **Two lines can be the same event.** `same_event` links the records. Count or report such an event once.
- **Whoever shows the ranking must also show `not_used` and `limitations`** of `ranking.json`, and the `limitations` of a finding.

## A candidate

`kind` is `variant` for a record of the integrated callset, and `finding` for a finding of a module without a record, such as the length of a repeat, the haplotypes of an HLA gene, methylation, or long equal stretches.
`id` is the ID of the record, or that of the finding in `findings.json`. A finding with records is not repeated: it is in `findings` of their `variant`.

`variant` has the place and the type that the callset gives. `duplicated` has the first and the last base of what an insertion doubles, if it is a second copy of the bases beside it, and otherwise it is null. Such a variant is a duplication
of these bases: the genes in it count, and it is not said to hit the gene at the place of the insertion.

A record is a candidate if one of the rules below says something about it. So a record that VEP could not judge is a candidate too.

### Its place

`points` is the sum of the points in `reasons`, and `rank` is 1 and the number of candidates with more points. Equal points give the same rank: nothing says which of them comes first. They are in the order of the genome.

Each reason has the `rule`, its `points`, the `source` that says so, and a `text` for a reader. A reason with 0 points only says why the variant is here. If a variant touches several genes, only the gene with the most points counts. It is
in `gene`, and the reasons for the others are in `genes`.

| `rule` | Applies if |
| --- | --- |
| `consequence` | VEP states a consequence that has points. The most severe one in any transcript of the gene counts. |
| `structural_in_gene` | A structural or copy-number variant touches the gene, and has no consequence with points. |
| `effect_unknown` | VEP did not judge the variant. |
| `clinvar_pathogenic`, `clinvar_conflicting`, `clinvar_benign` | ClinVar has the same change with such a classification. An established risk allele counts as pathogenic. |
| `panel_gene`, `hpo_gene` | The gene is in the panel of the referral, or has a known link to its HPO terms. |
| `never_seen` | No database has the variant. It does not apply if `why_check` has `never_assessed` or `module`, because the databases have the same difficulty with such places. |
| `frequent`, `common` | A database has it more often than one of the two limits. Only the higher limit counts. **It has 0 points if ClinVar has criteria for calling the variant pathogenic**: some known causes are frequent. |
| `every_copy` | Every copy has it: `ZYGOSITY` is `homozygous`, `hemizygous`, or `homozygous_or_hemizygous`. |
| `other_copy`, `maybe_other_copy` | [Another candidate in the gene](#two-hits-in-one-gene) is on the other copy, or could be. |
| `new` | `origin` in [`parents`](#its-parents) is `new`: each parent was looked at there, and does not have it. `maybe_parent` and `not_known` give no points. **This rule never makes a candidate of a record alone**, because most of the variants that seem to be new are errors. `new_variants.tsv` of [gwflow-ont-family-result](../gwflow-ont-family-result) has all of them. |
| `same_codon` | Another call changes the same codon, and both are on the same copy, or can be. VEP judges each of them alone. Together they can be a stop, or harmless. |
| `check` | The tier is `check`. The text has every reason, also one that this version does not know. |
| `module_finding` | A module found it, or it is a finding of a module. |
| `annotsv_pathogenic`, `annotsv_benign`, `exomiser_top`, `svanna_top` | These tools say so. |

The scores of Exomiser and SvAnna are on scales of their own, so they are never added or compared. Only the place in the list of the tool counts.

### Its parents

`parents` has what the parents say about a variant: `origin`, the answers of `mother` and `father`, their `notes`, and the `copy` with the variant by the parent who gave it, with `copy_by`. [gwflow-ont-family-result](../gwflow-ont-family-result#where-a-variant-comes-from) explains every name, and
has the numbers of the reads. It is null for a finding, and for every variant if no parent was compared. **Whoever shows it must also show `parents.limitations`** of `ranking.json`.

### Its genes

`genes` has every gene that the variant touches.

- **`transcripts` says which transcript each name belongs to.** An HGVS name is only correct for its transcript. `choice` is `mane_select`, `mane_plus_clinical`, `canonical` for a gene without MANE Select, or `most_severe` if the effect is worse in another transcript.
- **HGVS and VCF put a change in a repeat at different places.** VCF moves it to the start of the contig, and HGVS to the end of the transcript. `hgvs_offset` has the number of bases between them.
- **`same_codon` names the other calls in the same codon** that are on the same copy, or can be. Its `phase`, `reads_say`, and `parents_say` are those of [two hits](#two-hits-in-one-gene). `protein_position` has the amino acids that a variant changes.
- `gene_id` is as in `genes.tsv`. VEP can have another version of it, and HPO or the panel an earlier name. `genes_not_found` in `ranking.json` has the genes that the annotation does not know.
- `in_panel`, `hpo_terms`, and `inheritance` are null if the ranking had nothing to read, and false or empty if there is no link.
- `looked_at` has the answers of `genes.tsv` for the gene.

### Two hits in one gene

`partners` has the other candidates of the gene that could hit its other copy: a small variant, a deletion, a junction such as a translocation, or a finding such as a repeat. Of a junction, the side in the gene counts, whichever side the callset has. None of these is a partner:

- a record of the same event
- anything in a gene of which the sample has only one copy, such as most genes on chrX in a man, unless a duplication has a part of one of the two
- a variant on every copy, because it needs no second one
- a variant about which nothing says that it disturbs the gene

A variant that is `frequent` or `common` is a partner only if ClinVar or a module says that it matters. Otherwise it is in `partners_left_out`, on both sides, and nobody compared the copies.

| `phase` | Meaning |
| --- | --- |
| `other_copy` | The two are on different copies: they have the same phase set and different sides, a caller has both as two alleles of one genotype (`OTHER_COPY`), or one is a deletion and the other one is seen inside of it. |
| `same_copy` | They are on the same copy: they have the same phase set and the same side, and the sample has two copies here. |
| `unknown` | They are in different phase sets, one has no phase, or one is a finding or comes from the read depth. It is also `unknown` wherever the sample can have more copies than the two that a phase knows: with three copies, and if a duplication of any tier has a part of one of the two. Two variants on one side can be on different copies there. |

**`reads_say` and `parents_say` have the same three values, and show who says so:**

- `reads_say` is what the callset says: the phase of the reads, a genotype with both, or that one is seen inside of the other one. If the genotype and the phase contradict each other, it is `unknown`.
- `parents_say` compares `copy` of the two variants. Different parents mean `other_copy`, and the same parent means `same_copy`, also across phase sets. It is `unknown` if one of them has no `copy`, and null if no parent was compared.
- If only one of them knows, `phase` is what it says. **If they contradict each other, `phase` is `unknown`**, and `text` has both statements. Then a genotype or the phase is wrong, so look at the reads.

The reads do not say from whom a copy is. So `same_copy` in `reads_say` also holds for the two copies of chrX in XXY, whoever they come from.

What the reads say is only as sure as the phase between the two. `phase_weakest_link` in `looked_at` has the weakest link in the gene.

**A single hit in a recessive gene is a frequent result.** Then `one_hit` is a text for the reader. The second hit can be one of `other_calls`, which are the calls in the gene that are no candidates, or it can be in a part of the gene that nobody could judge.
`annotated.vcf.gz` has the other calls, with the gene in `GENE`. `one_hit` depends on `inheritance`, so it is null without the file of HPO.

### Its frequencies

`frequencies` has one entry for each database, with the kind of `reads` behind it: `long` for CoLoRSdb and the 1000 Genomes ONT samples, and `short` for gnomAD.

| `state` | Meaning |
| --- | --- |
| `found` | The database has it. `count` of `number` have the variant, and `share` is their quotient. |
| `doubtful` | The database has it, and marks the record as unreliable. The numbers do not count for the rank. |
| `not_found` | The database does not have it. **That is no proof that it is rare.** Nobody says whether the makers of the database could look at this place, and in a sequence that the genome has several times they often could not. CoLoRSdb also leaves out every variant that only one chromosome has. |
| `not_judged` | The database cannot say anything about it: it has no such contig or no such type of variant. **This is not a frequency of 0.** |
| `not_used` | The reference bundle does not have the database. |

- `unit` says what is counted: `alleles`, or `people` where the database only knows the number of copies of each person.
- On chrX, `number` counts one allele for a man and two for a woman, and `hemizygous` counts the men with the variant. On chrY and chrM, each person has one allele. The pseudoautosomal regions are on chrX.
- `match` says how the record of the database was found. `same_alleles` is the same change. `similar` is a structural variant of the same type with about the same place and length. **It can be another variant**, so compare `position`,
  `end`, and `length`. `others` has the number of further records that are similar too.

### The tools

`tools` says for each tool whether it looked at the variant: `annotated`, `nothing` if it had nothing to say, `not_given` if it cannot judge such a variant, `no_answer` if it left the variant out of its result, and `not_run`. The last three have a `reason`.
`genotype` is the genotype that the tool was given. `genotype_is_assumed` marks one that nobody states, so a statement of this tool about the inheritance is a guess.

## Every other call

`annotated.vcf.gz` has every record of the integrated callset, in the same order and with the same fields. New are:

| `INFO` | Content |
| --- | --- |
| `RANK`, `POINTS` | The place among the candidates |
| `NOT_RANKED` | Why it is no candidate. A record has either `RANK` or `NOT_RANKED`. |
| `GENE`, `CONSEQUENCE`, `HGVS` | What VEP says |
| `FREQUENCIES` | `DATABASE/STATE/COUNT/NUMBER` for each database |
| `CLINVAR` | `ID/CLASSIFICATION` for each record of ClinVar |
| `NOT_LOOKED_AT` | `TOOL/STATE` for each tool without an answer. `ranking.json` has the reasons. |

A space, a comma, `;`, `=`, and `%` inside of a value are written as `_`, `%2C`, `%3B`, `%3D`, and `%25`.

| `NOT_RANKED` | Meaning |
| --- | --- |
| `no_effect` | VEP only states consequences without points, such as a change deep in an intron or a synonymous one. |
| `no_gene` | It is in no gene. |
| `effect_unknown` | VEP did not run. Nobody knows whether the variant has an effect. |

These calls are not wrong, and not harmless. One of them can be the second hit in a recessive gene. No tool here judges a change of the splicing deep in an intron, or a change of an enhancer.

## What the ranking could not use

`ranking.json` has:

- `records`, `candidates`, and `not_ranked`: what became of every record. The numbers add up.
- `tools`: what each tool was given, what it answered, and what it left out, with the reasons.
- `databases`: the version of each one, and what its license leaves unclear.
- `hpo_terms` and `gene_panel`: what became of each term, and of the panel. **`gene_panel.genes` has every gene of the panel with `looked_at`**, and with the reasons if nobody looked at a part of it. `given` is its name in the panel.
- `parents`: which parents were compared, and the limitations of that. It is null if there was none.
- `genes_not_found`: in a term and in the panel, the names that the annotation of the callset does not know. At the top level, the genes that only a tool or a module knows.
- `not_used`: whatever is missing, with a sentence for the reader. `what` is `hpo_terms`, `gene_panel`, `tool`, `database`, `genes`, or `parents`. The last one is there only if the sample has a family in the run manifest. A referral without HPO terms or without a panel is here too, and its candidates are still listed.
- `rules` and `limits`: the points of every rule, and the limits for a frequent and a common variant.
- `limitations`: what this ranking can never tell.

## Test a checkout

Run `./dev check gwflow-ont-ranked-candidates` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
