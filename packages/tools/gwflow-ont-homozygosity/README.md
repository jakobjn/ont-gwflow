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

1. `bcftools roh` finds pieces of a stretch from the genotypes.
2. A piece ends where the next variant is more than `max_gap` bases away. Nothing is known about a centromere.
3. Pieces with at most `max_break` bases between them are one stretch. **Without this step, long stretches are missed**, because `bcftools roh` ends a piece at a few wrong variants, such as those of reads from another copy
   of a repeated sequence. In a public nanopore callset it cut a stretch of 12.3 Mb at four places with together 14,000 bases, and the longest piece had 4.8 Mb.
4. A stretch whose pieces together have at least `min_length` bases is a finding. The bases between the pieces do not count.

**A deletion looks the same as two equal copies**, because only one copy is left. So every finding says how many of its bases are in deletions of the merged callset and of the CNV callset, whatever their evidence. A deletion never
hides a stretch: every genome has about three deletions of 50 bases or more in each megabase, and a wrong one can be very long.

| Kind | When |
| --- | --- |
| `same_copies` | Deletions cover at most half of the stretch. The text names them from 100,000 bases on. If no CNV caller judged the chromosome, it says that one copy could be missing. |
| `missing_copy` | Deletions cover more than half of the stretch. The text says that one copy is probably missing. `stretches_that_are_mostly_deletions` counts these findings. |

| Detail | Meaning |
| --- | --- |
| `length`, `share_of_chromosome` | The number of bases, and their share of the whole chromosome in the reference |
| `bases_in_deletions` | The bases of the stretch that at least one deletion covers |
| `interruptions`, `bases_in_interruptions` | The places between the pieces, where the two copies seem to differ |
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

The tests run the real BCFtools on invented callsets of 30 Mb for each chromosome, with stretches, gaps, a large deletion, ordinary deletions, wrong variants, many short stretches, a third copy, one copy, and no variants at all.

By hand, the program ran on the SNVs of 10 public callsets of the 1000 Genomes Project (nanopore, Clair3), with invented deletions, three in each megabase. It found no stretch of 5 Mb in eight of them, and some in two.

`max_break` was chosen with a script that joins the pieces of `bcftools roh` in the same way. It ran on nine public callsets, seven of them among the ten. The table has the longest stretch of one of them. With 500,000 bases, short
stretches of ordinary genomes joined: one on chr11 went over 11.5 Mb with 48 interruptions, which were 7.3 Mb of it. No value made a wrong stretch of 5 Mb, because the interruptions do not count.

| `max_break` | The stretch of 12.3 Mb |
| --- | --- |
| 0 | Not found |
| 50,000 | Found, with 4 interruptions |
| 100,000 | The same |
| 200,000 | The same, and 0.2 Mb longer |

**No value is validated**, and no callset of this pipeline was used. A sample with a uniparental disomy that another test confirmed is what is missing.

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
