# gwflow-ont-sv-evidence

The structural variants of one sample, as one Composite Task. Three callers run side by side, and longcallD's callset is an input, so longcallD does not run again.

| Child | What it does |
| --- | --- |
| [`sniffles2`](../../tools/gwflow-ont-sniffles2), [`cutesv`](../../tools/gwflow-ont-cutesv), [`svpg`](../../tools/gwflow-ont-svpg) | Call structural variants, each independently of the others |
| [`consensus`](../../tools/gwflow-ont-sv-consensus) | Combines the four callsets, names the callers of each variant, and genotypes the variants with kanpig |

`sv_evidence` takes the `AlignedSample`, the `Callset` of longcallD, a karyotype document, `SvReferences`, and `SvParameters` with the parameters of each child.

- `SvReferences(fasta, fai, tandem_repeats, graph, par_regions)`: the names in the reference bundle are `fasta`, `fai`, `tandem_repeats_bed`, `minigraph_gfa`, and `par_regions`. Only Sniffles2 uses the tandem repeats, and only SVPG uses the graph.
- `SvParameters.from_profile(table)` reads the parameters from a science profile that has a table for each child, as in the [example](example/profile.toml).
- `resources` holds the cores, memory, and walltime of each child, and `images` can name a local image for each. Any other name is an error.
- Every file of every child is retained, with the name of the child in front: `sniffles2_vcf`, `consensus_vcf`, `consensus_raw_calls`, and so on.

**Judge a variant by `ERROR_MODES`, not by the number of its callers.** Sniffles2, cuteSV, and SVPG are one kind of evidence, and longcallD is another. See [who supports a call](../../tools/gwflow-ont-sv-consensus/README.md#who-supports-a-call).

**For some events, only one caller stands behind a variant.** SVPG and longcallD call only deletions and insertions. With the parameters of the science profile:

| Event | Found by |
| --- | --- |
| Deletion up to about 10 kb, insertion | All four, so both kinds of evidence are possible |
| Deletion from about 10 kb to 100 kb | Sniffles2, cuteSV, and SVPG |
| Inversion up to 100 kb, translocation that turns a piece around | Sniffles2 and cuteSV |
| Tandem duplication, and every deletion, inversion, or duplication above 100 kb | **Sniffles2 alone.** cuteSV found the shorter duplications, but rejected them itself. |
| Translocation that keeps the direction of both pieces | **cuteSV alone**, because of a [fault of Sniffles2 2.8.1](../../tools/gwflow-ont-sniffles2/README.md#why-version-281) |

The README of the consensus has [the table by caller](../../tools/gwflow-ont-sv-consensus/README.md#which-caller-finds-what), and says what these statements rest on.

If one caller fails, the others can finish. The next `gwflow run` starts only what is missing.

The [example](example/workflow.py) has the invented reads of a male person. The callset of longcallD is what longcallD wrote for them.

## Test a checkout

Run `./dev check gwflow-ont-sv-evidence` from the repository root. It installs this package, builds the images of the four tool packages, then runs the unit tests and the example on local workers with the real tools. See
the repository's [contributor instructions](../../../AGENTS.md).
