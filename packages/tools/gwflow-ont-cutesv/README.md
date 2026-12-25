# gwflow-ont-cutesv

Calls structural variants of nanopore reads with cuteSV 2.1.4.

`cutesv_call(alignment=AlignedSample(...), reference=Reference(fasta=, fai=), parameters=CallParameters(...), resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `sv.vcf.gz` | The calls of cuteSV, sorted, and without the date in the header |
| `versions` | `versions.json` | The versions of cuteSV and bcftools |

- An alignment without reads or without variants gives a callset without records.
- The sample name in the VCF is the first part of the alignment's key: `S1` for `S1.A3`.
- The job fails if the alignment is damaged. It also fails if cuteSV leaves out the calls of one type on one chromosome because of an error. cuteSV itself reports success then.
- The same alignment always gives the same file.

## What cuteSV does not do

- **Its genotypes are always diploid**, also on chrX and chrY of a male person. It has no option for that, and the Task does not change them.
- **It can write a call whose genotype is that of the reference.** Every tandem duplication that we planted on one of two copies has `0/0` and the filter `q5`. Such a record is what cuteSV wrote, so it stays.
- It has no option for tandem repeats.
- It describes an inversion with one `INV` record for each end, and the field `STRAND` says which one it is.
- The Task calls chr1 to chr22, chrX, and chrY, like longcallD. A breakend there can have its other end on another contig.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Option of cuteSV |
| --- | --- |
| `min_support` | `--min_support`, a **fixed number of reads**. cuteSV cannot choose it from the depth, and its documentation names no depth for its default of 10. |
| `min_mapping_quality` | `--min_mapq` |
| `min_sv_length`, `max_sv_length` | `--min_size`, `--max_size`. cuteSV writes no variant beyond them. They do not apply to breakends. |
| `max_cluster_bias_ins`, `diff_ratio_merging_ins` | `--max_cluster_bias_INS`, `--diff_ratio_merging_INS`: how near and how similar the insertions of two reads must be to be one variant |
| `max_cluster_bias_del`, `diff_ratio_merging_del` | The same for deletions. The help of cuteSV suggests values for each technology. |

## What was tested

- The tests run cuteSV on invented reads with 1% errors. They compare every record with the planted variants: deletions, insertions, a tandem duplication, an inversion, and both kinds of translocation. **No other caller of the
  pipeline reports a translocation that keeps the direction of both pieces.**
- **It has not run on a whole genome**, and the accuracy was not measured. The default resources are estimates.

## Privacy

The messages of cuteSV name the chromosomes with variants of each type. They go to `cutesv.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has the invented reads of a male person, which
[tests/synthetic_svs.py](../../../tests/synthetic_svs.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-cutesv` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-cutesv/images/runtime/envs/runtime
```
