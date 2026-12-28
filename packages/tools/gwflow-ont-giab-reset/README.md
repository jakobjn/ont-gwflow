# gwflow-ont-giab-reset

Downsamples the reads of a GIAB genome to one depth. It first turns published alignments back into the reads that the sequencer gave. samtools 1.25, Python 3.12. **Only for the benchmark.**

`giab_reads(genome=GenomeRuns(key, {run_key: AlignedRun(...)}), reference=, parameters=DepthParameters(depth=, seed=, min_read_quality=), resources=, image=)` retains one uBAM for each run, as
`reads_<run key>`, with `depth.json` and `versions.json`. A run can also be an `UnalignedRun(reads)`: a uBAM of another Task, which checked what the sequencer of a laboratory wrote. It needs no reset.

## Reset

The job first compares the file with the checksum of the publisher. Then it uses `samtools reset`. This is what the locked version does, checked on constructed alignments:

| In the alignment | In the reads |
| --- | --- |
| Reverse reads | In the direction of sequencing, with the qualities turned too. `MM` and `ML` already describe that direction, so they stay as they are. |
| Secondary and supplementary records | Left out. The primary record has all bases. |
| Duplicates and unaligned reads | Kept, without the duplicate flag |
| `MM`, `ML`, `MN`, `qs`, `ch`, `RG`, and all other tags of the basecaller | Kept, in the same order |
| `NM`, `MD`, `AS`, `SA`, and the like | Removed by samtools |
| `tp`, `cm`, `s1`, `s2`, `de`, `rl`, `nn`, `ms`, `cs`, `HP`, `PS`, `PC` | samtools would keep them, so the Task names them |
| `@RG` and `@PG` lines | Kept |
| `@SQ` and `@CO` lines | Removed by samtools |

- A primary record with hard clipping would have lost bases. minimap2 clips only supplementary records like that.

## Downsample

- **`depth` and `seed` have no defaults.** The result is the same for the same reads, depth, and seed.
- The depth of the reads is the number of their bases, divided by the known bases of chr1 to chr22 and chrX in the reference. All runs of the genome count together. Only reads that reach
  `min_read_quality` count, because the intake removes the others later.
- **It is not the depth of the alignment.** Unaligned reads and clipped ends count here, so mosdepth finds a somewhat lower one. A male genome has about 3% fewer bases than the formula
  assumes.
- The job fails if the reads have less depth than `depth`. It never uses all reads instead without a word.
- samtools chooses by a hash of the read name and the seed. So all records of a read stay or go together, and a lower depth with the same seed is a part of the higher one. The number of
  reads is random, so `depth.json` states the depth that was reached next to the one that was asked for.
- **The reads cannot get into production.** The Task adds a `@PG` line that says so, and it stays in every file made from the reads. The intake of production refuses such a file. It also refuses every file that
  was reset or aligned, and every run in the list of public runs of [gwflow-ont-samples](../../types/gwflow-ont-samples).
- If the published file was already downsampled with samtools, use another seed than its publisher.

## What was tested

- The tests run samtools on an invented alignment with every kind of record of the first table. They compare each read with the one that it was made from.
- By hand, on an alignment that minimap2 had written.
- **It has not run on a real GIAB file**, whose size is about 100 GB. The default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has an invented alignment, which [make_alignment.py](example/make_alignment.py) wrote. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-giab-reset` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-giab-reset/images/runtime/envs/runtime
```
