# gwflow-ont-verifybamid2

Estimates which fraction of the reads comes from another person, with VerifyBamID2 2.1.0.

`verifybamid2_contamination(alignment=AlignedSample(...), panel=ContaminationPanel(ud=, mu=, bed=, fasta=, fai=), resources=, image=)` retains `metrics.json`, a
[QC metrics document](../../types/gwflow-ont-samples/README.md#qc-metrics), and `versions.json`.

| Metric | Meaning |
| --- | --- |
| `contamination` | The estimate `FREEMIX`, from 0 to 0.5. It needs no genotype of the person. |
| `contamination_markers` | The number of markers that it is based on |
| `contamination_marker_depth` | Their mean depth |

- The option `--ReadType long` is for nanopore reads. It switches off the realignment for short reads (BAQ), and leaves out bases within 2 bases of an indel.
- VerifyBamID2 gives no estimate unless more than 1000 markers and more than 10% of the panel are covered. `contamination` then has this reason instead of a
  value. That happens for an alignment without reads. Any other failure fails the Task.
- In the tests with invented genomes, a contamination of 3% and of 10% gave estimates within a quarter of the true value. Nothing was tested on real reads.
- The program needs a processor with AVX2, because Bioconda builds it for `x86-64-v3`.

## Files to supply

The panel is what VerifyBamID2 calls SVD files, with the endings `.UD`, `.mu`, and `.bed`. Its authors
[publish panels](https://github.com/Griffan/VerifyBamID/tree/v2.1.0/resource) for GRCh38 with 10,000 and 100,000 markers. For long reads, take 10,000: they are far enough apart that one
read rarely covers two of them.

## Privacy

- **VerifyBamID2 contacts its authors.** After half of its runs, chosen at random, it requests `http://csgph.sph.umich.edu/ph/` with its name, its exit status, and a random number, but no
  data of the sample. It has no option against that. It honors `http_proxy`, so the Task points that at a local port where nothing listens. A test shows that the request goes there.
- It prints principal components, which describe the ancestry of a person. So its messages go to `verifybamid2.log` in the work directory of the job, and not to the job
  log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has invented reads, of which 5% come from another person. Its files were made
with [synthetic_sample.py](../../../tests/synthetic_sample.py). Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-verifybamid2` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-verifybamid2/images/runtime/envs/runtime
```
