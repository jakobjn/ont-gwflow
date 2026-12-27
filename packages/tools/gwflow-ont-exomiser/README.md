# gwflow-ont-exomiser

Orders the variants of one sample by the symptoms of the patient, with [Exomiser](https://github.com/exomiser/Exomiser) 15.1.0.

> **Exomiser itself has never judged a variant here.** Its data have 37 GB, so the tests run a [stand-in](#test-a-checkout). The real program was started to check the command, and stopped at the missing data as expected.

> **Some scores in its data are only for non-commercial or research use** ([License](#license)). The science profile of the production pipeline has Exomiser switched off.

`exomiser(callset=, referral=, data=Data(genome, phenotype), parameters=ExomiserParameters(...), resources=, image=)` retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result) with the name `exomiser`, and `versions`.

- `referral` is a JSON file with the list `hpo_terms`. It is a file because other users can read a command.
- `data` are the two archives as published, such as `2512_hg38.zip` and `2512_phenotype.zip`. The Task takes the release from their content.

## The analysis

It is the analysis `preset-genome-analysis.yml` of Exomiser 15.1.0, with three changes:

- Without the score REMM, because it needs another file, which the bundle does not have. So Exomiser says less about variants outside of genes.
- Without `alleleBalanceFilter`, because the integrated callset has no numbers of reads. Its tiers judge that.
- Without `failedVariantFilter`, because every variant is given as `PASS`. A tier of `check` must not remove one.

| Parameter | Value of the preset | Meaning |
| --- | --- | --- |
| `dominant_share`, `homozygous_share` | 0.001 | The largest share of the alleles for one variant on one copy, and for one on both |
| `compound_share` | 0.02 | The same for two different variants of a gene. The largest of all shares is the filter for every variant. |
| `mitochondrial_share` | 0.002 | The same for chrM |
| `min_gene_score` | 0.501 | Exomiser leaves out a gene that fits the symptoms less than this. |
| `predictors` | REVEL, MVP, ALPHA_MISSENSE, SPLICE_AI | The scores for the harm of a variant. **Each has its own license.** |

## The place

A variant has a statement `place` for each gene for which it counts: the best place of the gene over all ways of inheritance. The text has the way, the score, and the ACMG class that Exomiser gives by itself.

**A variant without a place can still be the cause.** Exomiser writes only what passes all of its filters, and does not say what became of the rest. All of these count as `nothing`, and `limitations` says so.

## What Exomiser gets

| Record | What happens |
| --- | --- |
| A small variant, or a structural one with its sequence or as a symbolic allele | It is given, also with the tier `check` and from the read depth. |
| An insertion with `DUPLICATED` | It is given as `<DUP>` of these bases, and not with its sequence. So Exomiser does not learn what a second copy inside of one exon does to the reading frame, which only VEP gets. This was not tried with the real data of Exomiser. |
| The genotype | From `ZYGOSITY` and not from `GT`: `1/1` for a variant on every copy, also on the only one, and otherwise `0/1`. The phase is left out, so Exomiser can take two variants on one copy as a pair. |
| A single end of a rearrangement | Not given, because the [documentation](https://exomiser.readthedocs.io) does not name it among the types that Exomiser compares |
| On a contig that is not a chromosome or chrM | Not given |
| An insertion whose length nobody knows | Not given |

Without a symptom in the referral Exomiser does not run, and the result gives this reason for every variant. It is not known here what Exomiser does with a term that its release of HPO does not have.

## Resources

The [documentation](https://exomiser.readthedocs.io) names at least 8 GB of memory for a genome with 4.4 million variants, and no time. The defaults are 32 GB and 12 hours. Java gets three quarters of the memory.

Each job unpacks its own copy of the data into its work directory, and removes it at the end. **That needs about 80 GB of space for each sample**, by the documentation. A directory that all samples share would save this, but a reference bundle has only files.

## License

The program has the AGPL 3.0. Its publisher states no license for the data as a whole. The documentation of Exomiser says about its scores:

- "REVEL scores are freely available for non-commercial use."
- "AlphaMissense Database Copyright (2023) DeepMind Technologies Limited. All predictions are provided for non-commercial research use only under CC BY-NC-SA license."
- "The trained models used by SpliceAI [...] are provided under the CC BY NC 4.0 license for academic and non-commercial use"

`predictors` can leave these out, but they are still in the data.

## Privacy

The files hold findings, and other users get no access to them. The symptoms are only in files and never in a command. The messages of Exomiser have the symptoms and genes, so they stay in the work directory. The job log gets only a reason that names neither.

## Test a checkout

Run `./dev check gwflow-ont-exomiser` from the repository root. [A small program](tests/stand_in/java) takes the place of Exomiser in the image of `gwflow-ont-integration`. It accepts only options and settings that Exomiser documents, and writes a table with the documented columns, but its scores are invented.
Two tests use the real image: Exomiser has to accept the command up to its data, and its own analysis of a genome has to have each step and setting in the same order. See the repository's [contributor instructions](../../../AGENTS.md).
