# gwflow-ont-longphase

Orders the variants of one sample by the copy of the chromosome that they are on, with LongPhase 2.1.1, and tags the reads by that copy.

| Factory | Retains |
| --- | --- |
| `longphase_phase(callset=, alignment=, karyotype=, reference=Reference(...), annotation=Annotation(...), parameters=PhaseParameters(...), resources=, image=)` | The callset with a phase, its phase blocks, and how completely each gene is phased |
| `longphase_haplotag(callset=, alignment=, reference=Reference(...), resources=, image=)` | A second copy of the alignment, in which the reads have a haplotype |

`callset` of the first one is the output of [gwflow-ont-support-tiers](../gwflow-ont-support-tiers), and that of the second one is the output of the first. Small variants, structural
variants, and the methylation in the tags `MM` and `ML` are phased together, once.

## Read this before you use a phase

- **A phase block is not a chromosome.** `0|1` in two records means the same copy only if the contig and `PS` are the same. The next block can have its copies the other way around. So
  group by `HP` **and** `PS`, and never by `HP` alone.
- Without the parents, nobody knows which copy is from the mother. Two variants of different blocks are as good as unphased.
- **A block is what LongPhase concluded, and not a proof.** If half of the reads across a place contradict the others, it still makes one block, and its order can be wrong. `PHASE_VOTES`
  and `weakest_link` show such a place. No limit is set for them, because no benchmark has measured one yet.

## The phased callset

`phased.vcf.gz` has every record of the callset, in the same order. Only these parts of a record change:

| Field | Meaning |
| --- | --- |
| `GT` | `0\|1` or `1\|0` if the variant has a phase. Any other genotype has no order. The order that kanpig gives to a few near calls is removed here, and stays in `GENOTYPES`. |
| `PS` | The phase block, or a dot. Every record has this field. |
| `PHASE_VOTES` | The votes for and against this phase. Each earlier variant with a clear link has about 20, so 20 left means that the order hangs on a single one. The first variant of a block has none. |
| `UNPHASED` | Why the variant has no phase. A variant that is on both copies, or on the only one, has neither a phase nor a reason. |

| `UNPHASED` | Meaning |
| --- | --- |
| `tier` | Its filter is not in `tiers`. |
| `genotype` | It does not say that one copy has the variant and the other one is like the reference, such as `./1` or `./.`. Every copy-number variant is one of these. |
| `copies` | The sample does not have two copies there, or it is not known for chrX and chrY |
| `bases` | An allele has open bases, such as N. |
| `type` | A duplication, an inversion, a breakend, or a change of several bases at once |
| `length` | A structural variant that is longer than `max_sv_length` |
| `position` | Another variant at the same position was phased. LongPhase knows only one at each. A single base comes first, then a short insertion or deletion. |
| `no_link` | LongPhase had it, and found no reliable link to another variant. It never phases the last variant of a chromosome. |

- **LongPhase never sees the callset.** It gets small files with the variants that it can phase, and only its answer comes back. By itself, it would give `./1` a second allele, and drop
  records at the same position. The job fails if the numbers of records do not add up.
- **The number of copies comes from the karyotype.** Three copies do not fit into two haplotypes, so a chromosome with a trisomy has no phase. An autosome without a clear number counts as two,
  as in the genotypes of the callers. Nothing is assumed about chrX and chrY if they are not clear. In a pseudoautosomal region, the copies on both of them count.
- **The methylation of chrX is not used.** Each cell of a woman has one inactive chrX, and it is not the same one in all cells.

`blocks.bed` has one line for each block: the contig, the first and the last changed base, the name of the block, and its number of variants.

## How completely a gene is phased

`genes.tsv` has a line for each gene of the annotation, with all its transcripts and introns, and nothing around it.

| Column | Meaning |
| --- | --- |
| `state` | See below |
| `heterozygous` | Variants on one of both copies, with **any** filter |
| `phased`, `blocks`, `largest_block` | Those with a phase, the number of their blocks, and the variants in the largest one. `largest_block` / `heterozygous` is the share that is phased. |
| `weakest_link` | The fewest votes that are left between two variants of the gene, or a dot. See `PHASE_VOTES`. |
| `not_tried` | Heterozygous variants that LongPhase did not get, for example because of their filter |
| `no_genotype` | Variants with `./1` or `./.`, which are not in the numbers before |

| `state` | Meaning |
| --- | --- |
| `complete` | All heterozygous variants are in one block. |
| `partial` | At least two of them are. |
| `none` | No two of them are. |
| `nothing_to_phase` | There are fewer than two. |
| `not_two_copies` | The gene is on one copy, on three, or on a sex chromosome that is not clear. |

`complete` says nothing about variants without a genotype, and nothing about variants that nobody called.

## The haplotagged alignment

| Tag | Meaning |
| --- | --- |
| `HP` | 1 for the first copy of the genotypes in the same block, and 2 for the second one |
| `PS` | The phase block in which `HP` has a meaning |
| `PQ` | LongPhase's confidence |

- Every other tag stays, also `MM`, `ML`, and `MN`, and so does every read. The job fails if a contig has another number of reads than before.
- **A read that reaches two blocks has no haplotype**, because LongPhase can give it the haplotype of one block with the name of the other one. Old tags are removed.
- **Only the small variants decide.** This version of LongPhase gives the reads of a deletion to the wrong haplotype. The methylation is left out because the haplotypes are there to
  compare it. So a read that only covers a deletion or methylated bases has no haplotype.
- Supplementary alignments are tagged on their own. Two parts of one read can be in different blocks.
- **It needs as much disk as the alignment.** The tags have to be in the file, because the tools for repeats, methylation, and structural variants read them there. The output of LongPhase goes
  through a pipe, so there is no third copy.

`metrics.json` counts the alignments that are `tagged`, that reach `several_blocks`, and that are `untagged`.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Meaning |
| --- | --- |
| `tiers` | The filters of the variants that are phased |
| `max_sv_length` | Longer deletions and insertions are not phased. The authors found that versions before 2.1.2 miss deletions that the aligner splits, and can put two of them on one copy. |
| `use_methylation` | Whether methylation that differs between the copies can join blocks. It makes the blocks longer. |

Everything else is LongPhase's own default for `--ont` with `--indels`.

## What was tested

- The tests run the real LongPhase 2.1.1 on an invented man with a known order of all variants. They show the order in each block, the join by methylation, each reason in `UNPHASED`, the
  numbers of each gene, the haplotype of each read, and that all tags and reads stay. They also show the faults of LongPhase that are described above.
- By hand, once: with invented reads of 30,000 bases and a depth of 30, it gave deletions of 1,000 to 15,000 bases the right phase. One of 19,000 was right too, but those of 17,000 and
  22,000 got no phase. minimap2 with `lr:hq` splits a read at a deletion of about 20,000 bases or more.
- **It has not run on a real genome.** The resources are estimates. LongPhase's authors measured 63 GB for the search for methylation with this version, 24 cores, and a depth of 10.
- **Version 2.1.2 corrects several faults**, and needs far less memory. Bioconda does not have it yet. Take it before clinical use, and run the tests again: some of them describe the old faults.
- Methylation also differs between the cell types of blood. What that does to the blocks is not known. LongPhase's authors tested with a cell line.

## Privacy

Error messages, the messages of LongPhase, and its list of methylated places can hold variants and the names of reads. They stay in the work directory of the job, and not in the job log. Other users
can read neither these files nor the outputs.

## License

LongPhase is under GPL-3.0. The image has the unchanged package of Bioconda, and this package only runs its command.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py).

## Test a checkout

Run `./dev check gwflow-ont-longphase` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-longphase/images/runtime/envs/runtime
```

The example is invented. Write it again with [tests/synthetic_haplotypes.py](../../../tests/synthetic_haplotypes.py).
