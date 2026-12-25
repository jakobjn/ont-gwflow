# gwflow-ont-cnv-merge

Merges the calls of Spectre, QDNAseq, and CNVpytor into one callset of copy-number variants. The merge is our own program.

`merge_cnvs(calls=, not_assessed=, fai=, parameters=MergeParameters(min_overlap=), resources=, image=)` takes the [depth calls document](../../types/gwflow-ont-samples/README.md#depth-calls) of each
caller that runs, and the reason for each that does not. Together, `calls` and `not_assessed` must name all of `CALLERS`.

| Output | File | Content |
| --- | --- | --- |
| `cnvs` | `cnvs.json` | The [CNV callset](../../types/gwflow-ont-samples/README.md#cnv-callset) |
| `vcf`, `tbi` | `cnvs.vcf.gz` | The same variants for tools that read VCF |
| `versions` | `versions.json` | The versions of Python and htslib |

**All three callers read the same depth, so they make the same errors.** They are one kind of evidence. The callset names them, and has no count of them. Never treat two callers as two confirmations.

## The merge

- Two calls belong together if they have the same type and chromosome, and share at least `min_overlap` of the shorter one. A call can link two others that do not overlap each other. This happens when one caller
  finds a variant in parts.
- The span of a merged variant goes from the first start to the last end. Every call keeps its own positions and copies.
- `min_overlap` has no default, because it belongs to the science profile of a pipeline.
- Without calls, both files are valid and have no variant. A caller that did not run is in `not_assessed`, and as `##not_assessed` in the header of the VCF.

## The VCF

It has no sample column, because the callers give no genotype. The alleles are `<DEL>` and `<DUP>`, and every record has `IMPRECISE` and `ERROR_MODE=read_depth`. `CALLERS` holds names. The copies are only in
`cnvs.json`, because the callers can disagree.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has invented calls of all three callers. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-cnv-merge` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. bcftools reads the merged VCF in one test. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-cnv-merge/images/runtime/envs/runtime
```
