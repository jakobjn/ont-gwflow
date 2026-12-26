# gwflow-ont-severus

Finds inversions, translocations, and complex rearrangements in one sample with [Severus](https://github.com/KolmogorovLab/Severus) 1.7, and compares each one with the merged callset.

`severus(alignment=, callset=, tandem_repeats=, contigs=, parameters=SeverusParameters(...), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result). Its loci are `inversions`, `translocations`, and `complex`, each in all main chromosomes. |
| `calls` | `severus.vcf` | All calls of Severus, also deletions, insertions, and duplications. If Severus could not judge the sample, the file has no calls, and its header says why. |
| `clusters` | `clusters.tsv` | The events in which Severus sees several calls that belong together |
| `versions` | `versions.json` | The version of Severus |

- `alignment` can be the one without haplotypes. `callset` is the merged callset, with or without a phase.
- `tandem_repeats` is the sorted BED file that [Severus publishes](https://github.com/KolmogorovLab/Severus/tree/1.7/vntrs) for the reference. The [reference bundle](../../pipelines/gwflow-ont-reference) has it as
  `tandem_repeats_bed`.
- `contigs` holds the length of each contig of the reference. `rearrangement_loci(contigs)` gives the loci without running anything.

## What the result says

**Every finding is a call to check** (`tier` in its details), because only the way in which reads align can show a rearrangement. Every person has some inversions, and errors of the reference genome look like
rearrangements too. So most samples have findings here, and nothing says which ones are rare or cause a disease.

| Locus | Findings |
| --- | --- |
| `inversions` | An inversion, or one side of it |
| `translocations` | A junction of two chromosomes. The two junctions of a balanced translocation are one finding. |
| `complex` | Several junctions that Severus counts as one event, also if there is an inversion or a translocation among them. A junction within a chromosome that no caller can name is here too. |

**Severus and the merged callset can differ**, because the callers of the merged callset look at the same reads in other ways. So the module compares both, and each difference is written down.

| `seen_by` | The summary says |
| --- | --- |
| `severus` and callers | "The merged callset has it too", or "only a part of it", with the type, the place, the tier, and the callers of its records |
| `severus` | "The merged callset has nothing like it" |
| Only callers | "Only the merged callset has this", and whether Severus saw it and rejected it |

Two calls are of the same junction if both places differ by at most `max_distance` bases. Their directions are not compared, because callers describe them in different ways.

**The module decides about no call of the merged callset**, because its loci are whole chromosomes. Each junction is also a variant of its finding, with the names of the records that are the same event. The
[integration](../gwflow-ont-integration) links them, and adds the junctions that the merged callset does not have.

Deletions, insertions, and duplications that belong to no event are left to the merged callset. `left_to_the_callset` counts them, and `severus.vcf` has them.

## When nothing is assessed

- The alignment has no reads, or none on one of the main chromosomes except chrY. Severus crashes on the first, and says nothing about the second.
- Half of the genome has a depth below 3 in the reads that Severus uses. It needs 3 reads of a junction, which is its own rule. `median_depth` has the depth, and there is no other limit.

If Severus cannot read the alignment, the Task fails.

## How Severus runs

- **Without a control sample it calls germline variants**, as its README says ("Without `--control-bam`, only germline variants will be called"). Its authors measured this with HG002.
- **It gets no panel of normals, and the reference bundle has none.** Severus takes the panel for a tumor without a control sample, to leave out the variants that are common in the population. This module looks for the variants that a person
  was born with. The panel that Severus publishes (`PoN_1000G_hg38.tsv.gz`) is made from 1KG_ONT_VIENNA, whose data reuse policy does not mention clinical use.
- It reads the alignment as if no read had a haplotype, and gets no phased callset. In our tests, it found the same events with and without haplotypes. With `--phasing-vcf`, version 1.7 wrote the wrong phase set for an event near the
  end of a phase set.
- It reports no messages to the job log, because they can hold findings. They are in `severus.log` in the work directory of the job. The plots of the events are there too, in `severus/all_SVs/plots`, until the directory is cleaned.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile).

| Parameter | Goes to |
| --- | --- |
| `min_share` | `--vaf-thr`, the smallest share of reads with the change |
| `min_mapping_quality`, `min_sv_length` | `--min-mapq`, `--min-sv-size` |
| `max_junction_distance` | `--bp-cluster-size` |
| `max_distance` | The comparison with the merged callset |

The number of reads that a junction needs is no parameter, because `--min-support` switches `--vaf-thr` off.

## What was tested

The tests run the real Severus on invented reads of 15,000 bases: an inversion, a balanced translocation, an event of four junctions, ordinary deletions, few reads, no reads, and a damaged alignment. **It has not run on a real
genome.** The default resources are estimates.

A test genome needs an ordinary variant on both sides of an event. Otherwise version 1.7 mixes up the directions of the event, because it joins the last breakpoint of one direction with the first of the other. A human chromosome has
many variants, so this does not happen there.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py). Its reads are invented, and
[synthetic_rearrangements.py](../../../tests/synthetic_rearrangements.py) writes them.

## Test a checkout

Run `./dev check gwflow-ont-severus` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Severus has the BSD 3-clause license. Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root. Severus itself is in [severus.lock](images/runtime/severus.lock), and is installed
without its dependencies. Otherwise its package brings Graphviz and a desktop toolkit, which Severus does not import.

```bash
./dev lock packages/tools/gwflow-ont-severus/images/runtime/envs/runtime
```
