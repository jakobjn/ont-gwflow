# gwflow-ont-spectre

Calls large copy-number variants on chr1 to chr22 from the read depth, with Spectre 0.3.3.

**The license is not cleared for clinical use.** Spectre is a research release under the Oxford Nanopore Technologies Public License 1.0. The science profile of production switches it off.

`spectre_calls(depths=BinDepths(bed=, summary=), small_variants=Callset(...), fasta=, fai=, parameters=SpectreParameters(...), resources=, image=)` takes the outputs of `mosdepth_bins` in
[gwflow-ont-mosdepth](../gwflow-ont-mosdepth), and small variants with the share of reads for each one, in the FORMAT field `AF` or `VAF`. DeepVariant writes `VAF`.

| Output | File | Content |
| --- | --- | --- |
| `calls` | `calls.json` | A [depth calls document](../../types/gwflow-ont-samples/README.md#depth-calls) |
| `vcf`, `bed` | `spectre.vcf`, `spectre.bed` | What Spectre wrote. Both are empty if it did not run. |
| `versions` | `versions.json` | The version of Spectre |

- **Only chr1 to chr22.** Spectre guesses the copies of chrX and chrY itself, and has no option for them.
- Spectre finds the depth of two copies from heterozygous variants, and stops with an error without them. The Task checks this first. A sample without reads, or without such a variant, gets a
  document without calls and with the reason.
- What Spectre prints can hold calls. It goes to `spectre.log` in the work directory of the job, which other users cannot read.
- Small variants without `AF` and `VAF` are a mistake in the workflow, so the job fails.
- The end of a call is the start of its last bin, because Spectre writes it so.
- The genome must be GRCh38. The gaps and the regions that Spectre leaves out are those in its own package. They are not made for GRCh38-GIABv3. Spectre also leaves out chromosomes shorter than 1 Mb.
- **What Spectre leaves out has a reason in `regions`**, so that it does not look normal. That is each bin that starts in one of these places, 584 Mb of the genome in all with bins of 1,000 bases.

`SpectreParameters` has `bin_size`, which must be the one of `mosdepth_bins`, and `min_length`, the shortest call (`--min-cnv-len`). They have no defaults, because they belong to the science profile of a
pipeline. The README of Spectre suggests bins of 1,000 bases.

## What was tested

The tests run Spectre on invented depths and variants: a deletion, a limit that excludes it, no reads, no heterozygous variant, and variants without the share of reads. A duplication was found by hand.
**It has not run on real reads or on a whole genome**, and not on the callset of DeepVariant. The default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) lacks one copy of 200,000 bases on chr3. Its genome has only unknown bases. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-spectre` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root. Spectre itself is in [spectre.lock](images/runtime/spectre.lock), and is installed without
its dependencies. Otherwise its package brings a desktop toolkit of 200 MB.

```bash
./dev lock packages/tools/gwflow-ont-spectre/images/runtime/envs/runtime
```
