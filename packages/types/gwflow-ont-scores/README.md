# gwflow-ont-scores

The document of benchmark scores, the truth set of a genome, and the use of each GIAB genome. It needs only Python, and has no Tasks.

| Name | What it is |
| --- | --- |
| `TruthSet(genome=, version=, vcf=, tbi=, regions=)` | The known variants of a genome, and the BED file of the regions where they are complete |
| `Origin(depth=, seed=, runs=, pipeline=, science_profile_sha256=, campaign_sha256=)` | Which reads the calls were made from, each run as `SequencedRun(run_id, basecall_model, modified_base_model)`, and by which pipeline |
| `PRODUCTION_ARM`, `FINAL_CALLSET` | The arm of production, `A3`, and the callset that a report is made of, `A3.resolve_pass`. An acceptance can rest only on scores of that one. |
| `SCORES_SCHEMA` | The [JSON Schema](src/gwflow_ont_scores/scores.schema.json) of a scores document, version 2. Check one with `schema_problems` of [gwflow-ont-samples](../gwflow-ont-samples). |
| `SV_SCORES_SCHEMA` | The [JSON Schema](src/gwflow_ont_scores/sv-scores.schema.json) of the scores of structural and copy-number variants, version 2 |
| `ERROR_OVERLAP_SCHEMA` | The [JSON Schema](src/gwflow_ont_scores/error-overlap.schema.json) of the errors that callsets have in common, version 1. [gwflow-ont-error-overlap](../../tools/gwflow-ont-error-overlap) explains how to read them. |
| `purpose_problem(genome, purpose)` | Why a genome cannot be used for `fit` or `test`, or `None` |
| `genome_limitations(genome)` | What no score of this genome can show |

## HG003 is the test genome

Rules, thresholds, and choices are made on the genomes for fitting: HG001, HG002, and HG004 to HG007. HG003 is kept back, and shows how well the fixed rules work. So `purpose_problem`
refuses HG003 for `fit`, and every other genome for `test`. Each scores document states the purpose, so a program that fits rules must refuse a document whose `purpose` is `test`.

- **HG003 is not independent.** It is the father of HG002, so half of its variants are also in a genome for fitting.
- The ONT model of DeepVariant 1.10 [was trained](https://github.com/google/deepvariant/blob/v1.10.0/docs/deepvariant-details-training-data.md) on HG001, HG002, and HG004 to HG007, without
  chr20 to chr22. Footnote 9 of the linked training document describes the exclusion. So DeepVariant scores better on these genomes than on a new one.

## Scores

One document holds the scores of one callset from one scorer, with a row for each stratum and type.

- The counts are always there. `recall` and `precision` are `{"value": 0.98, "reason": null}`, or `{"value": null, "reason": "no calls to score"}` where there is nothing to divide by. There
  is no F1 score, because it hides which of the two is low.
- `unit` says what is counted. Do not compare the counts of documents with different units.
- `input` counts the records that were left out of the truth and of the calls, by reason.
- `limitations` belongs to the scores. Show it with them.
- `origin` has the depth and the seed of the downsampled reads, their runs with the basecall models, the version of the benchmark, and checksums of the science profile and the exact validated campaign file. Do not compare scores
  with different origins.
- `truth_chromosomes` has the chromosomes with confident regions. The scores say nothing about a variant on any other one.

Raise `schema_version` with every incompatible change. Version 2 added `origin` and `truth_chromosomes`.

## Scores of structural and copy-number variants

They have a schema of their own, with a row for each stratum, type, and length. `truth_tp`, `truth_fn`, `calls_tp`, `calls_fp`, and `outside_confident` mean the same as above, with one difference:

- **A variant counts as found also if its genotype is wrong or missing.** `genotype_right`, `genotype_wrong`, `genotype_missing`, and `genotype_not_compared` add up to `truth_tp`.
- `truth_tp_refined` and `calls_tp_refined` count the variants that match only when all bases of their region are compared.

## The table of events

`events.tsv.gz` of [gwflow-ont-score-svs](../../tools/gwflow-ont-score-svs) has one line for each variant of the truth and of the calls that has a count. `errors.tsv.gz` of
[gwflow-ont-score-small](../../tools/gwflow-ont-score-small) has only those that were missed or are false, and lacks `refined` and `called_as`.

| Column | Meaning |
| --- | --- |
| `side`, `result` | `truth` with `found` or `missed`, or `calls` with `true`, `false`, or `outside_confident` |
| `refined` | `yes` if it matches only when all bases of its region are compared |
| `genotype` | For a found variant: `right`, `wrong`, `missing`, or `not_compared`. For a small variant, `wrong` says that the genotype is the only error. |
| `chromosome`, `start`, `end` | The changed bases of the reference, as in BED. For an insertion, both positions are the same. |
| `type`, `length` | |
| `id` | For the truth, it is the same in the tables of all callsets that were scored with the same Task and truth. For a small variant, it holds the alleles. |
| `called_as` | The ID of the record in the callset or the truth |
| `strata` | The strata of the variant, with commas between them |

## Test a checkout

Run `./dev check gwflow-ont-scores` from the repository root. The tests of [gwflow-ont-score-small](../../tools/gwflow-ont-score-small) check real documents against the schema. See the
repository's [contributor instructions](../../../AGENTS.md).
