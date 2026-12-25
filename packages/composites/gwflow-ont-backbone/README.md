# gwflow-ont-backbone

One callset with all variants of a sample, as one Composite Task. Every variant names its callers and has a tier. The later steps annotate and report from this callset.

| Child | What it does |
| --- | --- |
| [`merge`](../../tools/gwflow-ont-aardvark) | Compares the small variants of DeepVariant and longcallD with Aardvark, carries the structural variants of the consensus along, and lists what became of every input record |
| [`tiers`](../../tools/gwflow-ont-support-tiers) | Gives each variant `PASS` or `check`, adds the read depth and the copy-number variants, and lists the regions that need a closer look |

`backbone(calls=BackboneCalls(callsets=Callsets(...), cnvs=), karyotype=, reference=Reference(...), parameters=BackboneParameters(...), resources=, images=)`

- `Callsets` has the callsets of DeepVariant and longcallD, and the consensus of the structural variants with its table. `cnvs` is the JSON document with the copy-number variants.
- `Reference(fasta, fai, tandem_repeats, par_regions)`: the names in the reference bundle are `fasta`, `fai`, `tandem_repeats_bed`, and `par_regions`.
- `BackboneParameters.from_profile(table)` reads the parameters from a science profile that has a table for each child, as in the [example](example/profile.toml).
- `resources` holds the resources of each child, and `images` can name a local image for each. Any other name is an error.
- Every file of every child is retained, with the name of the child in front.

| Output | Content |
| --- | --- |
| `tiers_vcf` | The callset, with `PASS` or `check` in the filter |
| `tiers_mosaic_vcf` | The mosaic variants of longcallD. They stay apart, and never pass. |
| `tiers_unresolved` | One line for each region with a call that does not pass, for the conflict resolution |
| `merge_calls` | One line for each input record, with what became of it |

What each part of the callset can and cannot tell:

| Variants | Compared by | Can pass with |
| --- | --- | --- |
| Small variants | Aardvark, in tandem repeats and elsewhere | DeepVariant and longcallD |
| Structural variants with a sequence, below 10 kb | The consensus, and with the small variants near them | Two of: reads (Sniffles2, cuteSV, SVPG), longcallD, DeepVariant, read depth |
| Longer ones, and duplications | The consensus alone. They bypass the merge. | Reads and read depth |
| Inversions and breakends | The consensus alone. They bypass the merge. | **Nothing. They are always `check`,** because only one kind of evidence can find them. |
| Copy-number variants | They bypass the merge. | Read depth and reads |

The example has the invented callsets of both tools.

## Test a checkout

Run `./dev check gwflow-ont-backbone` from the repository root. It installs this package, builds the images of the two tool packages, then runs the unit tests and the example on local workers with the real tools. See
the repository's [contributor instructions](../../../AGENTS.md).
