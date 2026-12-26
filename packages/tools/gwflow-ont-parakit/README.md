# gwflow-ont-parakit

Finds some known variants of CYP21A2, and its fusions with the pseudogene CYP21A1P, with [Parakit](https://github.com/jmonlong/parakit) 0.2.0. Such changes cause congenital adrenal hyperplasia.

The gene and the pseudogene lie in two copies of the same 33,000 bases, the RCCX modules. A person can have more or fewer modules, and an aligner cannot tell them apart well. Parakit aligns the reads to a graph of
public genomes in which both modules are one, and then looks at the places where they differ.

`parakit(sample=, reference=ParakitReference(...), parameters=ParakitParameters(markers=), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result) |
| `calls` | `calls.tsv` | All that `parakit call` wrote, also variants without a known meaning. The file names the reads. |
| `versions` | `versions.json` | The versions of the tools |

- `sample` is the sorted alignment to the whole genome. The reads within 300,000 bases of the modules are aligned again, and their haplotypes are not used.
- `ParakitReference(graph, nodes, config, clinvar)` has the files of the [reference bundle](../../pipelines/gwflow-ont-reference/README.md) with the names `parakit_graph`, `parakit_nodes`, `parakit_config`, and `parakit_clinvar`.
- `markers` is the option `-m` of `parakit call`. Its default is 20.
- `parakit_loci()` gives the loci without running anything.

| Locus | What it is |
| --- | --- |
| `known_variants` | Findings of the kind `known_variant` with `change`, `protein_change`, `clinvar_id`, `classification`, `reads`, and `other_reads` |
| `fusions` | The regions of this locus are both modules, because a deletion or a fusion can have its ends anywhere in them. Findings of the kind `fusion` with `starts_as_pseudogene`, the places `first_module` and `second_module`, and `reads` |

## What it cannot find

- **Only 16 variants.** The list from ClinVar has 84, but Parakit can only find those that its graph has. These come from the pseudogene. No other variant of the gene is found, and the general callers are not reliable here.
- **A deletion that ends in the last 2,500 bases of the module.** Parakit needs 10 markers behind the change. Such a deletion removes the whole gene and goes into TNXB. Only the number of modules shows it.
- **A change in reads that end within the module.** The program of Parakit drops the last part of a read. So it sees a fusion only in reads that reach from before the change to the end of the module.
- **Which variants are on the same chromosome.** `parakit diplotype` tries to say it, but this package does not run it. Its authors [advise](https://github.com/jmonlong/parakit#faq) to believe the calls from
  the reads instead if the two disagree, and say that short reads make it fail. From its code, it can run without an end for some reads.

## Most changes of module are not fusions of the gene

`parakit call` reports each place where reads change from one module to the other. **It reported one for the GRCh38 sequence itself.** In the 130 modules of the 41 people in the graph, its rule finds such a change
in 14. All of them are in C4A and C4B, before the gene, because some people have a long C4B. CYP21A2 is whole in such a module.

So a change is a finding only if the module lacks some of the gene: it goes from the pseudogene to the gene behind the start of the gene, or away from the gene before its end. None of the 14 is one. The measurement
`changes_of_module_that_leave_the_gene_whole` counts the others.

## When it is not assessed

**Parakit does not say this itself.** Without a single read, it ends without an error, and its table is the same as that of a person without a variant. So the job counts what Parakit could see.

- `known_variants`: at one of the 16 places, fewer than 3 reads show the module of the gene, and no variant was found. Three is the fixed limit of Parakit. The gene can also be missing.
- `fusions`: fewer than 3 reads reach from before the gene to the end of its module, and no fusion was found. Such a read has at least 10,000 bases.

The limit does not mean that a sample above it is fine. In a test with 3 reads at each position of each copy, Parakit missed a fusion, although 5 reads could have shown it. The measurements have both numbers.

## The number of modules

`parakit copy` gives two estimates, from the reads that go over an end of a module and from the depth. Most people have four modules. For invented people with 3, 4, and 5 modules and 15 reads at each position of each copy, the
estimates were off by up to 1.6. So they are only measurements, and no finding depends on them. The job does not run the command if there are too few reads, because it then ends with an error.

## What was tested

- The tests run the real tools on a small invented graph in the format of Parakit: a known variant, a fusion in both directions, a change before the gene, a gene that is missing on both chromosomes, no reads, few reads, short
  reads, and a graph of another place.
- By hand, the program ran on the real graph with invented reads of the public GRCh38 sequence. It found 518T>A and a deletion of 30,000 bases with its end in the gene.
- **It has not run on Nanopore reads of a real person.** The public files of Parakit have one, but that is a patient, so it was not used.

**The people in the graph look too good.** They are 41 samples of the first release of the Human Pangenome Reference Consortium, such as HG00733 and HG01243. There is no graph without one of them. The samples HG001 to HG007 of Genome in
a Bottle are not among them.

## License

Parakit and GraphAligner are under the MIT license, and so is SAMtools. This allows clinical use. The list of variants is from ClinVar, which is in the public domain.

- Version 0.2.0 is of 2026-04-24, and its authors call it active development. The method is only [a preprint](https://doi.org/10.1101/2025.02.07.25321404).
- There is no Conda package, so the image has the files of the commit of version 0.2.0.
- **This version does not start as it is**, because its authors forgot the file `parakit_plot.py`. It only draws, so the image has an empty one. Later commits have the file, but also a new way to find fusions, and no release.
- The authors use GraphAligner 1.0.17b or the newest. The image has 1.0.20.
- The list from ClinVar is of September 2024, and is made for this graph.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py). Its graph, its reads, and the person are invented.

## Test a checkout

Run `./dev check gwflow-ont-parakit` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml) for the tools, or [the other one](images/runtime/download/environment.yml) for what downloads Parakit, and write the lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-parakit/images/runtime/envs/runtime
```
