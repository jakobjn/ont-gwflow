# gwflow-ont-candidate-ranking

Puts the variants and findings of one sample into the order in which a person should look at them, and writes every reason for each place. It is a Python program of this package, with bgzip and tabix of htslib 1.25. It runs no annotation tool.

[gwflow-ont-ranked-candidates](../../types/gwflow-ont-ranked-candidates) explains every file and every name in them, and what a reader may conclude. This page says how the files are made.

`candidate_ranking(annotations=, referral=, knowledge=, databases=, parameters=RankingParameters(...), family=None, resources=, image=)` retains the files of `RankedCandidates` under the names of its fields, and `versions`.

| Input | Content |
| --- | --- |
| `annotations` | `Annotations(callset, tools)`: the [integrated callset](../../types/gwflow-ont-integrated-callset), and for **every** name in `TOOLS` either its [two files](../../types/gwflow-ont-annotation-result) or a sentence for the reader that says why it did not run |
| `referral` | A JSON file with `hpo_terms`, a list, and `gene_panel`, a name or null. It is a file because other users can read a command. |
| `knowledge` | `GeneKnowledge(hpo_terms=, hpo_genes=, gene_names=, gene_panels=)`: `hp.obo` and `phenotype_to_genes.txt` of the Human Phenotype Ontology, the complete set of HGNC, and a table of the laboratory with the columns `panel` and `gene`. Each can be missing. |
| `family` | For the proband of a family, the [`FamilyResult`](../../types/gwflow-ont-family-result). The ranking reads `family.json` and `origins.vcf.gz`. |
| `databases` | A `Database` for each file of the reference bundle that a tool reads, also for those that the bundle does not have. They are only for the list of versions. |

## How the order is made

1. It goes through the callset and the results of all tools once, in the order of the callset. **A tool that answers about a record that is not there, or in another order, stops the Task.**
2. A record is a candidate if there is a reason to look at it: a consequence with points, an effect that nobody knows, a structural variant in a gene, a classification in ClinVar, a finding of a module, an opinion of AnnotSV, Exomiser, or SvAnna, or another call in the same codon.
   Two kinds of consequences count only if the variant is not frequent and its gene is in the panel or has a link to an HPO term of the referral: those in an exon of a gene without a protein, such as RNU4-2, and those in an untranslated region. A genome has too many of them.
   A gene of the panel, a rare variant, a second hit, or a variant that can be new is no reason alone. **Every other record stays in `annotated.vcf.gz` and says why it is no candidate.**
3. The findings of modules without a record become candidates too. No tool has seen them, so they only have the points of their kind and of their gene.
4. Two candidates in one gene can be a hit on both copies. The phase, a genotype with both as two alleles, or a deletion around the other variant says whether they are on different copies. If nobody knows, the candidate says so and gets fewer points. That is always so with three copies or in a duplication, because a phase knows only two sides. Where the sample has only one copy of the gene,
   there is no other one to hit, unless a duplication adds one.
   **If the parents were compared, they also say on which copy each of the two is.** This settles most pairs that the reads leave open. If the reads and the parents contradict each other, nobody knows it, and the candidate shows both statements.
5. The points of all reasons are added up. **If a variant touches several genes, only the gene with the most points counts**, or a long deletion would always be the first one.

Four things that this order does on purpose:

- **Nothing gets lost because of a limit.** A frequent variant, one that ClinVar calls benign, and one with the tier `check` lose points, and stay in the list.
- **ClinVar counts more than the frequency.** Some recessive diseases come from a rare severe variant and a frequent weak one. So a frequent variant is a second hit if ClinVar or a module says that it matters, and it keeps its points if ClinVar has criteria for calling it
  pathogenic. An entry with "no assertion criteria provided" is not enough for that. A frequent variant about which nobody says anything is left out of the pairs, and `partners_left_out` names it.
- **The scores of Exomiser and SvAnna are never compared.** They are on different scales, so only the place in the list of each tool counts.
- **Equal points give the same rank.** Nothing says which of the two is more important.

**Genes are compared by their ID without its version**, because VEP and the annotation of the callset can have different versions. HPO names genes by their NCBI number and symbol, and a panel can have an earlier name. `gene_names` translates both. An earlier name that two genes had
says nothing. Without this file, only the symbols of the annotation count. Every name that stays unknown is in the result. In HPO 2026-12-09, all 5,283 genes have the current symbol of HGNC 2026-12-01, and 3 of them have no Ensembl ID there.

**The parents change nothing else.** A variant from a healthy parent keeps its points, because it can still cause a recessive disease, and a parent can have a disease without knowing it. `parents` of each candidate says where it is from. If the laboratory withholds the comparison, the ranking is the same as without parents,
and only a sentence in `not_used` says so. Findings of modules are not compared here. `findings` of `family.json` says whether a parent has a finding at the same place.

A term of HPO that was merged or replaced counts as its successor. The points for HPO are the share of the usable terms of the referral to which the gene is linked, rounded, and at least 1. `phenotype_to_genes.txt` already has the more general terms, so a general term of the
referral finds the genes of the special ones below it, and not the other way round.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile). **No value is validated.**

| Parameter | Meaning |
| --- | --- |
| `points` | The points of each rule. `clinvar_benign`, `frequent`, `common`, `check`, and `annotsv_benign` cannot raise a candidate, and the others cannot lower one. |
| `consequences` | The points of each consequence, by its term in the Sequence Ontology. **One without points is no reason to look at a variant.** One with 0 points is. `non_coding_transcript_exon_variant`, `mature_miRNA_variant`, `5_prime_UTR_variant`, and `3_prime_UTR_variant` count only [for the question of the referral](#how-the-order-is-made). |
| `findings` | The points of each kind of finding of a module, and `other` for a kind without an entry |
| `frequent_share`, `common_share` | A variant that a database has more often than this share gets the points of `frequent` or `common`. |
| `min_number` | A database with fewer alleles or people at a place does not make a variant frequent. |
| `top_places` | The first places of Exomiser and SvAnna that get points |

## Memory and time

It keeps only the candidates in memory. 5 million invented small variants, of which 2 million are in a gene and 50,000 are candidates, took 3 minutes and 660 MB on one core. `candidates.jsonl` then had 143 MB. With 10,000 candidates, it took 150 MB. **No real sample was ranked yet**, so nobody knows how many candidates one has. Every missense variant and every one near a splice site is a candidate, also a common one, so expect tens of thousands.

## Privacy

The files hold findings, and `ranking.json` also has the referral. Other users get no access to them. A message of the program can hold a variant or a term, so the messages stay in `rank.log` in the work directory. The job log gets only a reason that names no variant and no person.

## Test a checkout

Run `./dev check gwflow-ont-candidate-ranking` from the repository root. The [example](example/workflow.py) is invented: two variants on different copies of a gene, a repeat and a deletion in another gene, and a common variant. See the repository's
[contributor instructions](../../../AGENTS.md).
