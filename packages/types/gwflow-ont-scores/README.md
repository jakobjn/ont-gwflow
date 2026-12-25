# gwflow-ont-scores

The document of benchmark scores, the truth set of a genome, and the use of each GIAB genome. It needs only Python, and has no Tasks.

| Name | What it is |
| --- | --- |
| `TruthSet(genome=, version=, vcf=, tbi=, regions=)` | The known variants of a genome, and the BED file of the regions where they are complete |
| `SCORES_SCHEMA` | The [JSON Schema](src/gwflow_ont_scores/scores.schema.json) of a scores document, version 1. Check one with `schema_problems` of [gwflow-ont-samples](../gwflow-ont-samples). |
| `purpose_problem(genome, purpose)` | Why a genome cannot be used for `fit` or `test`, or `None` |
| `genome_limitations(genome)` | What no score of this genome can show |

## HG003 is the test genome

Rules, thresholds, and choices are made on the genomes for fitting: HG001, HG002, and HG004 to HG007. HG003 is kept back, and shows how well the fixed rules work. So `purpose_problem`
refuses HG003 for `fit`, and every other genome for `test`. Each scores document states the purpose, so a program that fits rules must refuse a document whose `purpose` is `test`.

- **HG003 is not independent.** It is the father of HG002, so half of its variants are also in a genome for fitting.
- The ONT model of DeepVariant 1.10 [was trained](https://github.com/google/deepvariant/blob/v1.10.0/docs/deepvariant-details-training-data.md) on HG001, HG002, and HG004 to HG007, without
  chr20 to chr22. So DeepVariant scores better on these genomes than on a new one.

## Scores

One document holds the scores of one callset from one scorer, with a row for each stratum and type.

- The counts are always there. `recall` and `precision` are `{"value": 0.98, "reason": null}`, or `{"value": null, "reason": "no calls to score"}` where there is nothing to divide by. There
  is no F1 score, because it hides which of the two is low.
- `unit` says what is counted. Do not compare the counts of documents with different units.
- `input` counts the records that were left out of the truth and of the calls, by reason.
- `limitations` belongs to the scores. Show it with them.

Raise `schema_version` with every incompatible change.

## Test a checkout

Run `./dev check gwflow-ont-scores` from the repository root. The tests of [gwflow-ont-score-small](../../tools/gwflow-ont-score-small) check real documents against the schema. See the
repository's [contributor instructions](../../../AGENTS.md).
