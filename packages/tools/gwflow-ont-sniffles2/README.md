# gwflow-ont-sniffles2

Calls structural variants of nanopore reads with Sniffles2 2.8.1.

`sniffles2_call(alignment=AlignedSample(...), reference=Reference(fasta=, fai=, tandem_repeats=), parameters=CallParameters(...), resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `sv.vcf.gz` | The calls of Sniffles2 as it wrote them, without the date in the header |
| `snf` | `sv.snf` | Sniffles2's own file with all candidates, for calling a family together |
| `versions` | `versions.json` | The version of Sniffles2 |

- `tandem_repeats` is a BED file, not compressed, with the tandem repeats of the reference. Sniffles2 then groups the reads inside a repeat in another way. The bundle for GRCh38 has the one
  that Sniffles2 distributes, as `tandem_repeats_bed`. The job fails if it has none of the chromosomes.
- An alignment without reads or without variants gives a callset without records.
- The sample name in the VCF is the first part of the alignment's key: `S1` for `S1.A3`.
- The job fails if the alignment is damaged. Sniffles2 itself reports success if it cannot read one chromosome, and leaves out its variants.
- The same alignment always gives the same VCF file.

## What Sniffles2 does not do

- **Its genotypes are always diploid**, also on chrX and chrY of a male person. The Task does not change them. The option `--genotype-ploidy` accepts only 2.
- **It misses translocations that keep the direction of both pieces.** Version 2.8.1 reports a breakend only if a read continues on the other strand. The test data have
  such a translocation. cuteSV reports it. Sniffles2 does not, not even at a depth of 40 and with `--no-qc`. In its source, the function `for_bnd` skips such reads.
- It describes an inversion as one `INV` record and also as up to four `BND` records.
- The Task calls chr1 to chr22, chrX, and chrY, like longcallD. It names them, because Sniffles2 skips a contig shorter than 1 Mb that is not named.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Option of Sniffles2 |
| --- | --- |
| `min_support` | `--minsupport`. With `auto`, it is 1.5 reads and a tenth of the depth, rounded. Three quarters of that depth come from the region of the variant, and the rest from the whole chromosome. The default of 2.8.1 is 3 reads, although its help says `auto`. |
| `min_mapping_quality` | `--mapq` |
| `min_sv_length` | `--minsvlen`. Sniffles2 writes no variant that is shorter. Its default `~50` would keep somewhat shorter ones that have good support. |

## What was tested

- The tests run Sniffles2 on invented reads with 1% errors. They compare every record with the planted variants: deletions, insertions, a tandem duplication, an inversion, and a translocation.
- **It has not run on a whole genome**, and the accuracy was not measured. The default resources are estimates.

## Privacy

The messages of Sniffles2 count the variants. They go to `sniffles2.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has the invented reads of a male person, which
[tests/synthetic_svs.py](../../../tests/synthetic_svs.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-sniffles2` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-sniffles2/images/runtime/envs/runtime
```
