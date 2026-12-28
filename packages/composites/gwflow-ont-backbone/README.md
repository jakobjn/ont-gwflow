# gwflow-ont-backbone

One callset with all variants of a sample, as one Composite Task. Every variant names its callers and has a tier. The calls that do not pass get a second look on a pangenome graph.
**Later steps must use the callset of the last step, `resolve_vcf`.**

| Child | What it does |
| --- | --- |
| [`merge`](../../tools/gwflow-ont-aardvark) | Compares the small variants of DeepVariant and longcallD with Aardvark, carries the structural variants of the consensus along, and lists what became of every input record |
| [`tiers`](../../tools/gwflow-ont-support-tiers) | Gives each variant `PASS` or `check`, adds the read depth and the copy-number variants, and lists the regions that need a closer look |
| [`windows`](../../tools/gwflow-ont-graph-genotype) | Chooses the regions of the sample that get a second look, up to a cap. Conflicts come first. |
| [`graph`](../../tools/gwflow-ont-graph-genotype) | Aligns the reads of these regions to a pangenome graph, and genotypes the calls there with `vg call`. It has one job for each chromosome, and each always writes an answer, so the plan never depends on the calls. |
| `resolve` | `tiers` again, by the same rule, but with the answers of the graph. It reads the result of `merge`, and not that of `tiers`. |
| [`verdict`](../../tools/gwflow-ont-quality-gate) | Flags a sample with more unresolved regions than the cap, or with calls on a chromosome that the graph lacks. It stops no sample. |

`backbone(sample=, calls=BackboneCalls(callsets=Callsets(...), cnvs=), alignment=, karyotype=, reference=Reference(...), contigs=, graph=PangenomeIndex(...),
parameters=BackboneParameters(...), resources=, images=)`

- `sample` is the name in the verdict. `alignment` is the `AlignedSample` that the callers used, and must have the same key as the callsets.
- `Callsets` has the callsets of DeepVariant and longcallD, and the consensus of the structural variants with its table. `cnvs` is the JSON document with the copy-number variants.
- `Reference(fasta, fai, tandem_repeats, par_regions)`: the names in the reference bundle are `fasta`, `fai`, `tandem_repeats_bed`, and `par_regions`. `contigs` has the length of each contig.
- `PangenomeIndex(gbz, distances, minimizers, zipcodes, parts)`: the names in the reference bundle are `vg_graph`, `vg_distances`, `vg_minimizers`, and `vg_zipcodes`. The mapping `parts` gives the file for each chromosome, such as `vg_graph_chr1`.
  **A benchmark must use the graph that
  leaves its samples out** (`loo_*`). The graph of the HPRC has the assemblies of the usual benchmark samples, so it would confirm their variants by their own truth.
- `BackboneParameters.from_profile(table)` reads the parameters from a science profile that has a table for `merge`, `tiers`, `windows`, and `graph`, as in the [example](example/profile.toml). `resolve` uses the values of
  `tiers`. `graph_error_mode = "none"` in that table switches the effect of the graph off, and the answers still stand in the callset.
- `resources` holds the resources of each child, and `images` can name a local image for each. Any other name is an error.
- Every file of every child is retained, with the name of the child in front. Only `windows` and `verdict` have the plain name.

| Output | Content |
| --- | --- |
| `resolve_vcf` | **The callset to use,** with `PASS` or `check` in the filter, and the answer of the graph for each call that it was asked about. A genotype that comes from the graph has the old one beside it, in `GENOTYPE_BEFORE`. |
| `resolve_mosaic_vcf` | The mosaic variants of longcallD. They stay apart, and never pass. |
| `resolve_unresolved` | One line for each region with a call that still does not pass, for a person to look at. It says what the graph answered, and that no local assembly has looked at the region. |
| `verdict` | The verdict on the second look |
| `merge_calls` | One line for each input record, with what became of it |
| `tiers_vcf` | The callset before the second look, to see what the graph changed |

What each part of the callset can and cannot tell:

| Variants | Compared by | Can pass with |
| --- | --- | --- |
| Small variants | Aardvark, in tandem repeats and elsewhere | Two of: DeepVariant, longcallD, the graph |
| Structural variants with a sequence, below 10 kb | The consensus, and with the small variants near them | Two of: reads (Sniffles2, cuteSV, SVPG), longcallD, DeepVariant, read depth, the graph |
| Longer ones, and duplications | The consensus alone. They bypass the merge. | Reads and read depth |
| Inversions and breakends | The consensus alone. They bypass the merge. | **Nothing. They are always `check`,** because only one kind of evidence can find them. |
| Copy-number variants | They bypass the merge. | Read depth and reads |

**The graph can only confirm a variant that somebody in it has.** A variant that is new in the sample's family is not in the graph, so it stays `check` if one kind of evidence found it. That is no evidence against it.
The graph never removes a call. The README of the [graph genotyping](../../tools/gwflow-ont-graph-genotype) lists its answers, and that of the [tiers](../../tools/gwflow-ont-support-tiers) says what each one does.

The example has the invented callsets of both tools, with reads and a small graph. No run has used the graph of the HPRC yet.

## Test a checkout

Run `./dev check gwflow-ont-backbone` from the repository root. It installs this package, builds the images of the four tool packages, then runs the unit tests and the example on local workers with the real tools. See
the repository's [contributor instructions](../../../AGENTS.md).
