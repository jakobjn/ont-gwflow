# gwflow-ont-targeted-modules

Judges the genes and regions that the callers of the whole genome cannot, and says for each of the others that nobody did. This is one Composite Task.

| Child | Tool package | What it judges |
| --- | --- | --- |
| `locityper` | [locityper](../../tools/gwflow-ont-locityper) | Which haplotypes of a pangenome fit genes such as those of HLA best |
| `parakit` | [parakit](../../tools/gwflow-ont-parakit) | Some known variants of CYP21A2, and its fusions with the pseudogene |
| `mitoscope` | [mitoscope](../../tools/gwflow-ont-mitoscope) | Small variants and large deletions of the mitochondrial genome |
| `homozygosity` | [homozygosity](../../tools/gwflow-ont-homozygosity) | Long stretches in which both copies of a chromosome are the same |
| `repeats` | [repeats](../../tools/gwflow-ont-repeats) | The length of the repeats that the laboratory has chosen, with LongTR and STRdust |
| `severus` | [severus](../../tools/gwflow-ont-severus) | Inversions, translocations, and complex rearrangements |
| `modkit` | [modkit](../../tools/gwflow-ont-modkit) | The methylation of imprinted regions in each haplotype. **The license of modkit allows research only.** |
| `unassessed` | [unassessed](../../tools/gwflow-ont-unassessed) | Nothing. It writes the result of each module that does not run, and of `never_assessed`. |

**Every module has a result in every sample, and all have [the same form](../../types/gwflow-ont-module-result).** The output `<module>_result` is always there. Read the modules from the outputs whose name ends with `_result`, and
do not list them by hand. The other outputs have the name of their child in front, such as `mitoscope_vcf`.

A module whose own gate fails still succeeds, and its result says what it did not assess. **A module that crashes stops everything that takes a result from this composite**, also one of another module.

## Genes that are never assessed

The result `never_assessed_result` has them, with the cause `always`: SMN1 and SMN2, PMS2, and GBA1. Each lies in a region that the genome has more than once.

- `regions` has all copies of the region, so that a reader of the callset can mark every variant there. The callers of the whole genome do report variants in them.
- `genes` also names the other genes with a copy in these regions, such as NAIP, RSPH10B, and MTX1. The same doubt applies to them.
- This holds even if a tool offers an answer. A panel of Locityper with a locus in one of these regions is refused.

## Inputs

`targeted_modules(alignment=, untagged_alignment=, callset=, karyotype=, cnvs=, contigs=, references=, parameters=, resources=, images=)`

- `alignment` is the alignment whose reads have a haplotype, `untagged_alignment` the one before that, and `callset` the phased callset. All have the same Instance key. Only Severus takes `untagged_alignment`, because it reads the
  haplotype of a read without its phase set.
- `karyotype` is the document of [gwflow-ont-karyotype](../../tools/gwflow-ont-karyotype), and `cnvs` that of [gwflow-ont-cnv-merge](../../tools/gwflow-ont-cnv-merge).
- `contigs` holds the length of each contig of the reference.
- `ModuleReferences(...)` has the names of a reference bundle. A module whose file is missing does not run, and its result says which file.
  `locityper_loci` is read while the workflow is planned. Without it, the locus `panel` stands for all loci that a laboratory could choose.
  `strchive_loci` and `imprinted_regions` are read then too, and `versions` must have the version of each by its name, because the results name it.
- `ModuleParameters.from_profile(table)` reads a switch such as `with_mitoscope` and a table for each module, as in the [example](example/profile.toml). Nothing has a default.
- **The laboratory chooses the repeats**, as the names in `loci` of the table `repeats`. If this list is empty, no repeat is looked at, and the result says that nobody has chosen.
- `resources` and `images` are mappings by child, with plain options as in a site profile. The resources of a module that does not run may stay.

## Add a module

1. Write a tool package whose Task retains a module result as `result`, and that gives its loci without running anything.
2. Add its files to `ModuleReferences`, its switch and its parameters to `ModuleParameters`, its resources to `CHILDREN`, and its name to `MODULES`, with what it looks for and the files that it needs.
3. Add it in `targeted_modules`: one `add(...)`, and its loci for when it does not run.

## Tests

The [example](example/workflow.py) runs the real tools on invented data, but not Locityper, Parakit, LongTR, STRdust, Severus, and modkit, because it has no files for them. The tests run each of them on data of its own. Development builds need the images of the tool packages in an `[images]` table in [profile.toml](example/profile.toml), and the k-mers that the README of
[mitoscope](../../tools/gwflow-ont-mitoscope#install-for-a-workflow) explains.

Run `./dev check gwflow-ont-targeted-modules` from the repository root. It installs this package and builds the images of the tool packages,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
