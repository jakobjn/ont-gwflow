# gwflow-ont-cnv-evidence

Calls large copy-number variants (CNVs) of a sample from the depth of its alignment, and retains one callset. This is one Composite Task.

| Child | Tool package | What it does |
| --- | --- | --- |
| `coverage` | [mosdepth](../../tools/gwflow-ont-mosdepth) | Measures the depth of equal bins for Spectre |
| `spectre` | [spectre](../../tools/gwflow-ont-spectre) | Calls chr1 to chr22. It can be switched off. |
| `qdnaseq` | [qdnaseq](../../tools/gwflow-ont-qdnaseq) | Calls chr1 to chr22 |
| `cnvpytor` | [cnvpytor](../../tools/gwflow-ont-cnvpytor) | Calls chrX and chrY, with the copies that the karyotype gives |
| `merge` | [cnv-merge](../../tools/gwflow-ont-cnv-merge) | Merges the calls into one callset |

**The three callers read the same depth, so together they are one kind of evidence.** The [callset](../../types/gwflow-ont-samples/README.md#cnv-callset) names the callers of each variant, and never counts them. CNVs stay a
class of their own. This composite does not merge them with the structural variants of other callers.

## Inputs

`cnv_evidence(alignment=, karyotype=, references=, parameters=, resources=, images=, small_variants=)`

- `karyotype` is the document of [gwflow-ont-karyotype](../../tools/gwflow-ont-karyotype). Only the job of `cnvpytor` reads it, so the plan is the same for every sample.
- `CnvReferences(fasta, fai, qdnaseq_bins, par_regions)` has the names of a reference bundle. A caller whose file is missing does not run, and the callset says so.
- `CnvParameters.from_profile(table)` reads `with_spectre` and one table for each child, as in the [example](example/profile.toml). Nothing has a default.
- Only Spectre needs `small_variants`, a `Callset` with the share of reads for each variant.
- `resources` and `images` are mappings by child. The value in `resources` holds plain options, as in a site profile. Unknown children are refused. The resources of a caller that does not run may stay.

## Without Spectre

The license of Spectre is not cleared for clinical use. With `with_spectre = false`, there is no `coverage` and no `spectre`, and the plan is complete without them. The callset lists Spectre in `not_assessed`. The other callers
keep their results when the switch changes.

## Outputs

`cnvs` is the callset, and `vcf` and `tbi` are the same variants as VCF. The other outputs have the name of their child in front, such as `qdnaseq_calls`, `qdnaseq_bins`, and `cnvpytor_table`.

A sample without reads gets a callset without variants, in which every region has the reason.

## Sizes and depth

What the callers can find depends on their bins, on the depth, and on the length of the reads. No setting here assumes a depth. The READMEs of [qdnaseq](../../tools/gwflow-ont-qdnaseq/README.md#which-bins-to-use) and
[cnvpytor](../../tools/gwflow-ont-cnvpytor/README.md#what-it-can-find) have simulations. Smaller CNVs need the callers of structural variants.

## Tests

All tools run on synthetic reads: the [example](example/workflow.py) with a deletion that both QDNAseq and Spectre find on chr3 and one that CNVpytor finds on chrX, and a sample without reads. **Nothing here has run on real reads**, and the
limits are not validated. Development builds need the images of the tool packages in an `[images]` table in [profile.toml](example/profile.toml).

Run `./dev check gwflow-ont-cnv-evidence` from the repository root. It installs this package and builds the images of the tool packages,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
