# gwflow-ont-modkit

Measures the methylation of imprinted regions for each haplotype with [modkit](https://github.com/nanoporetech/modkit) 0.6.4.

**The license of modkit allows research only**, so [production](../../pipelines/gwflow-ont-production) has this module switched off. See [License](#license).

`modkit(alignment=, karyotype=, reference=, regions=, parameters=ModkitParameters(...), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result), with one locus for each region |
| `methylation` | `methylation.tsv` | The numbers of each group of reads, also in regions that were not assessed |
| `versions` | `versions.json` | The version of modkit |

- `alignment` is the alignment with haplotypes, as [gwflow-ont-longphase](../gwflow-ont-longphase) writes it. `karyotype` is the document of [gwflow-ont-karyotype](../gwflow-ont-karyotype).
- `regions` is the list of imprinted regions of [PatMat](https://github.com/vahidAk/PatMat), with the name of its release. The file must exist when the workflow is defined. `methylation_loci(regions, min_studies)` gives the loci without
  running anything.

## What the result says

**The module says how much is methylated, and on how many reads.** It has no measurements of healthy people. So it never says that something is abnormal, and every region that it can measure has a finding of the kind `methylation`. The
title of a region says which copy is usually methylated, according to the list. The reads of one person do not show which copy comes from the mother.

- For each haplotype, the summary has the share of the calls with 5mC and with 5hmC, the number of calls, and the number of reads. A call is one CpG in one read.
- **The name of a haplotype means something only within its phase set.** If a region has more than one phase set, each one has its own numbers. `modkit pileup --phased` does not do this. It splits the reads by the tag `HP` alone, so in our
  test with two phase sets, both haplotypes looked half methylated although one copy was fully methylated and the other one not at all. The module therefore uses `modkit extract calls`, and joins its table with `PS` and `HP` of each read.
- A chromosome with one copy, such as chrX in a man, has no haplotypes. All its reads are one group, and this is no failure.
- modkit does not count the least certain calls. `least_probability` has the limit that it found, and `unsure_calls` in the table their number.
- LongPhase can use methylation to join phase blocks. It does not use it to decide the haplotype of a read.

## When a region is not assessed

- No phase set has reads of both haplotypes, or no read has a sure call. There is no other limit on the depth, and the number of reads is always reported (`reads_…`).
- The chromosome has three copies or none, or their number is not clear.
- No read of the regions has methylation. modkit stops with an error on such an alignment, so the module looks first.

**The reason then has the methylation of all reads together.** If one copy of a region is lost, or if both copies come from the same parent, the reads have no variants that tell two copies apart. So the region is not assessed, and this
number is what a person can look at.

If the alignment is damaged, the Task fails. modkit 0.6.4 waits forever for a damaged file, so samtools reads the regions first.

## Regions

`Imprinted_DMR_List_V1.GRCh38.tsv` in the repository of PatMat has 192 regions from five studies, with the studies that found each of them (doi:10.7554/eLife.77898). PatMat has the GPL 3.0. The list has no region on chrX or chrY.
`min_studies` chooses the regions that so many different studies found. With 3, there are 62.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile). `unsure_calls` goes to `--filter-percentile`. The limit comes from the calls in the regions only, not from the whole genome.

## License

modkit is under the "Oxford Nanopore Technologies PLC. Public License Version 1.0".

- It grants rights "solely for Research Purposes". These are "internal research and not intended for or directed towards commercial advantages or monetary compensation".
- An image is an "Executable Form". You may give it to others under the same license, if they learn how to get the source, and if it costs no more than its distribution. The image has a note with this in `/opt/modkit-license.txt`.
- Ask Oxford Nanopore Technologies before you use a result for a patient.

## What was tested

The tests run the real modkit on invented reads: two haplotypes, two phase sets that meet in a region, one and three copies, a haplotype without reads, reads without methylation, no reads, and a damaged alignment. **It has not run on real
reads**, and no value is validated. The default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py). Its files are invented, and
[synthetic_methylation.py](../../../tests/synthetic_methylation.py) writes them.

## Test a checkout

Run `./dev check gwflow-ont-modkit` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-modkit/images/runtime/envs/runtime
```
