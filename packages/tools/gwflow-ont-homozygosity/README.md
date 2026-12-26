# gwflow-ont-homozygosity

Finds long stretches of a chromosome in which both copies are the same, with `bcftools roh` 1.25 and a rule of its own.

`homozygosity(callset=, karyotype=, cnvs=, contigs=, parameters=HomozygosityParameters(...), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result). Its loci are chr1 to chr22 and chrX. |
| `versions` | `versions.json` | The version of BCFtools |

- `callset` is the merged callset, with or without a phase. Only changes of single bases with the filter `PASS` count.
- `karyotype` is the document of [gwflow-ont-karyotype](../gwflow-ont-karyotype), and `cnvs` that of [gwflow-ont-cnv-merge](../gwflow-ont-cnv-merge).
- `contigs` holds the length of each contig of the reference. `homozygosity_loci(contigs)` gives the loci without running anything.

## What a stretch means

**Two equal copies, and nothing more.** The sample alone does not say why they are equal.

- Both copies can come from one parent (uniparental disomy). Then a chromosome or a part of it is a stretch, if that parent gave the same copy twice. **If the parent gave two different copies, nothing is seen
  here.** Only the parents, or the methylation of the genes that depend on the parent, can show it.
- Both parents can have given the same piece, because they share an ancestor. Everybody has such pieces, and most are short.
- Stretches on many chromosomes can therefore say something about the family. The document lists each stretch, and neither adds them up nor interprets them. No message about them goes to the job log, and other users can
  read neither the result nor the files in the work directory.
- A recessive disease can come from any variant in a stretch, because both copies have it.

## The rule

1. `bcftools roh` finds the stretches from the genotypes.
2. A stretch ends where the next variant is more than `max_gap` bases away. Nothing is known about a centromere.
3. **A deletion looks the same as two equal copies**, because only one copy is left. So the deletions of the merged callset and of the CNV callset are cut out of the stretches, whatever their evidence.
   `stretches_shortened_by_deletions` counts the stretches that this changed. If no CNV caller judged the chromosome, the finding says that one copy could be missing.
4. What is left and has at least `min_length` bases is a finding of the kind `same_copies`.

| Detail | Meaning |
| --- | --- |
| `length`, `share_of_chromosome` | The number of bases, and their share of the whole chromosome in the reference |
| `checked_for_deletions` | Whether a caller of copy-number variants judged this chromosome |
| `imprinted_chromosome` | Whether the chromosome is one of the `imprinted_chromosomes`, on which some genes depend on the parent that they come from |

## When a chromosome is not assessed

- The karyotype does not show two copies: one copy of chrX, a third copy, or a number that is not clear.
- It has fewer than `min_snvs` usable variants. A chromosome of a person has tens of thousands.

At a low depth, a caller can miss one of two alleles, and a stretch then looks longer than it is. No limit on the depth is validated, so the module has none.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile). `allele_frequency` and `genotype_error` go to `--AF-dflt` and `--GTs-only`. The callset holds only one sample and only
places with a variant, so BCFtools cannot know how common a variant is, and assumes the same number for all.

## What was tested

The tests run the real BCFtools on invented callsets of 30 Mb for each chromosome, with stretches, gaps, deletions, a third copy, one copy, and no variants at all. **It has not run on a real callset**, and no value is validated.
A sample with a uniparental disomy that another test confirmed is what is missing.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py).

## Test a checkout

Run `./dev check gwflow-ont-homozygosity` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-homozygosity/images/runtime/envs/runtime
```
