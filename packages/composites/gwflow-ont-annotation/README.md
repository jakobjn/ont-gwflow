# gwflow-ont-annotation

Annotates the integrated callset of one sample without a network, and ranks its candidates. This is one Composite Task.

| Child | Tool package | What it adds | In the science profile |
| --- | --- | --- | --- |
| `vep` | [vep](../../tools/gwflow-ont-vep) | The effect on each transcript, and the names of the change in HGVS | On |
| `known_variants` | [known-variants](../../tools/gwflow-ont-known-variants) | How often long-read and short-read collections have a variant, and what ClinVar says | On |
| `annotsv` | [annotsv](../../tools/gwflow-ont-annotsv) | An ACMG class for deletions and duplications | **Off.** Nobody states a license for its annotations. |
| `exomiser` | [exomiser](../../tools/gwflow-ont-exomiser) | The place of each variant by the symptoms | **Off.** Some scores in its data are for non-commercial or research use only. |
| `svanna` | [svanna](../../tools/gwflow-ont-svanna) | The place of each structural variant by the symptoms | **Off.** The license allows only non-commercial use, and no use for a diagnosis. |
| `candidate_ranking` | [candidate-ranking](../../tools/gwflow-ont-candidate-ranking) | The rank of each candidate, with every reason for it | Always runs |

**The ranking works without any of the other tools, and says which one did not run and why.** That is either the switch in the science profile, with the reason from the license, or a file that the reference bundle does not have.
A tool that fails stops the composite, so nobody gets a ranking that silently lacks one.

Without VEP, only large variants in a gene and what another tool speaks for can be candidates. The result then counts every other small variant as `effect_unknown`.

## Inputs

`annotation(callset=, referral=, references=, parameters=, resources=, family=None, images=)`

- `callset` is an [IntegratedCallset](../../types/gwflow-ont-integrated-callset).
- `referral` is a JSON file with `hpo_terms`, a list, and `gene_panel`, a name or null. It is a file because other users can read a command.
- `family` is the [FamilyResult](../../types/gwflow-ont-family-result) of the proband of a family. Only the ranking reads it, so the other tools do not wait for the parents.
- `AnnotationReferences(...)` has the names of a reference bundle. Only the genome and its index are required. `sources` has the version, the note, and any doubt about clinical use of each file by its name, and the ranked result lists them.
- `AnnotationParameters.from_profile(table)` reads a switch such as `with_annotsv`, and a table for each child, as in the [example](example/profile.toml). Nothing has a default.
- `resources` and `images` are mappings by child, with plain options as in a site profile. The resources of a tool that does not run may stay.

| Files of the bundle | For |
| --- | --- |
| `genes_gff3` | VEP. It uses no cache of Ensembl. |
| `colorsdb_small_vcf`, `colorsdb_sv_vcf`, `ont1000g_sv_vcf`, `gnomad_small_vcf`, `gnomad_sv_vcf`, `clinvar_vcf` | The known variants. One of them is enough, and the result names each missing one. |
| `annotsv_annotations` | AnnotSV |
| `exomiser_hg38`, `exomiser_phenotype` | Exomiser |
| `svanna_db`, `svanna_similarity`, `hpo_json`, `hpo_annotations`, `mim2gene`, `gene_names` | SvAnna. [The reference pipeline makes the similarity table](../../pipelines/gwflow-ont-reference#add-the-table-of-related-symptoms). |
| `hpo_terms`, `hpo_genes`, `gene_names`, `gene_panels` | The ranking |

## Outputs

`candidates`, `ranking`, `variants`, and `variants_tbi` are the files of [RankedCandidates](../../types/gwflow-ont-ranked-candidates), which explains what a reader may conclude. The other outputs have the name of their child in front, such as `vep_summary`.

## Offline

No job uses a network. A test runs all six children in containers without one, and every tool still gives its answer.

## Add a tool

1. Write a tool package whose Task retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result), and add its name to `TOOLS` of the ranking.
2. Add its files to `AnnotationReferences` and `READS`, its switch and its parameters to `AnnotationParameters`, and its resources to `CHILDREN`.
3. Add it in `annotation` with one `add(...)`. If its license is the reason for a switch that is off, add that to `WHY_OFF`.

## Tests

The [example](example/workflow.py) runs VEP, the comparison, and the ranking on invented data. One test runs all five tools on the same four variants, each with a small invented database in its real format.
**Exomiser is the only one with a [stand-in](../../tools/gwflow-ont-exomiser#test-a-checkout) there**, because its data have 37 GB. The test names it in `STAND_INS`. No tool has run here with its whole database.

Development builds need the images of the tool packages in an `[images]` table in [profile.toml](example/profile.toml). Run `./dev check gwflow-ont-annotation` from the repository root. It installs this package and builds the images, then runs the tests and the example on local workers.
See the repository's [contributor instructions](../../../AGENTS.md).
