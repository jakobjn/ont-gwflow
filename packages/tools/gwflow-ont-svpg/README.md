# gwflow-ont-svpg

Calls structural variants of nanopore reads with SVPG 1.5.0. It compares the reads with a pangenome graph too.

`svpg_call(alignment=AlignedSample(...), reference=Reference(fasta=, fai=, graph=), parameters=CallParameters(...), resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `sv.vcf.gz` | The calls of SVPG, sorted, without the date in the header, and with the name of the sample |
| `versions` | `versions.json` | The versions of SVPG, minigraph, and bcftools |

- `alignment` is an ordinary BAM file of minimap2. SVPG aligns only the reads with a variant to the graph, with minigraph.
- `graph` is the SV graph of minigraph in rGFA format, compressed or not. The bundle for GRCh38 has it as `minigraph_gfa`. Its reference must be the same as `fasta`: the job
  fails if a called chromosome does not have the same length in both. It needs no tandem repeats.
- An alignment without reads or without variants gives a callset without records. SVPG itself fails then, so the Task writes the file.
- The sample name in the VCF is the first part of the alignment's key: `S1` for `S1.A3`.
- The job fails if the alignment is damaged, or if minigraph fails. SVPG itself ignores a failure of minigraph.
- The same alignment always gives the same file. SVPG takes 100 random reads of a place that has more. The Task gives it a fixed seed.

[run_svpg.py](src/gwflow_ont_svpg/run_svpg.py) starts SVPG with these repairs. They fit version 1.5.0, so check them before you change the version.

## What SVPG does not do

- **With an alignment to the reference, it calls only deletions and insertions.** Its documentation lists duplications, inversions, and breakends too. Its source collects only the first two from a BAM
  file. In the test data it leaves out the inversion and the translocation. It reports the duplication as an insertion of the same length, 610 bases after the start of the duplication.
- **Its genotypes are always diploid**, also on chrX and chrY of a male person. It has no option for that, and the Task does not change them.
- The flag `PAN_KNOWN` marks a variant that the graph has too. That is no evidence for or against the call.
- The Task calls chr1 to chr22, chrX, and chrY, like longcallD.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Option of SVPG |
| --- | --- |
| `min_support` | `--min_support`, a **fixed number of reads**. SVPG cannot choose it from the depth. Its default is 2. Its documentation suggests 2 reads below 10x, 3 from 10x to 20x, 4 from 20x to 50x, and 10 above that for nanopore reads. |
| `min_mapping_quality` | `--min_mapq` |
| `min_sv_length`, `max_sv_length` | `--min_sv_size`, `--max_sv_size` |

## What was tested

- The tests run SVPG on invented reads with 1% errors and an invented graph. They compare every record with the planted variants: deletions, insertions, a tandem duplication, an inversion, and
  a translocation.
- **It has not run on a whole genome, or with the graph of the Human Pangenome Reference Consortium**, and the accuracy was not measured. The default resources are estimates.

## Privacy

The messages of SVPG count the variants. They go to `svpg.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has the invented reads of a male person, which
[tests/synthetic_svs.py](../../../tests/synthetic_svs.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-svpg` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-svpg/images/runtime/envs/runtime
```
