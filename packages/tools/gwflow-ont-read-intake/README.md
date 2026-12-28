# gwflow-ont-read-intake

Reads delivered uBAM and uCRAM files, for the `validate` command and for the intake Task. samtools 1.25, Python 3.12.

| Name | What it does |
| --- | --- |
| `read_intake(run=, parameters=, resources=, image=)` | The Task. It turns the delivered files of one run into one filtered uBAM. |
| `FilterParameters(min_read_quality=)` | The quality cut-off. It has no default, because it belongs to the science profile of a pipeline. |
| `PreparedRun(run_id=, basecall_model=, modified_base_model=, reads=)` | A run whose reads another Task made. `read_intake` takes it in place of a delivered `Run`. |
| `check_files(files, accepted=, refuse=, ...)` | Checks all files of a delivery, each a `Delivery` with its entries in a manifest. It finds what `inspect` finds, read IDs that occur twice, and read groups with another sample, run, model, or barcode. The `validate` commands of production and of the benchmark use it. |
| `inspect(path, ...)` | Checks one file in a single pass: format, end-of-file marker, SHA-256 checksum, alignment, read groups, methylation tags, and Q-scores |
| `decoder(image, files)` | The command that decodes uCRAM files in `validate` |
| `samtools_command(image)` | Runs samtools from the image outside a Task |

## What the Task does

It declares the run as one Logical input, identified by run ID, both models, and the count, bases, and digest of its records.
The identity is the same for uBAM and uCRAM, so a run that is delivered again in the other format keeps Reuse. The Task reads every
file again, and fails unless the reads match that identity.

| Output | File | Content |
| --- | --- | --- |
| `reads` | `reads.bam` | The reads that reach the cut-off, in the order of the delivery, with all their tags |
| `metrics` | `metrics.json` | Read count, yield, N50, and quality before and after the filter. See [Read metrics](../../types/gwflow-ont-samples/README.md#read-metrics). |
| `records` | `records.json` | The count, bases, and digest of the delivered reads, before the filter |
| `versions` | `versions.json` | The versions of Python and samtools |

The header of `reads.bam` joins the headers of the files. If several files describe the same read group or program ID, the first
description is kept, as in `samtools merge -c -p`. That can happen when some reads were basecalled after the run.

The benchmark downsamples its reads in a Task, and passes them as a `PreparedRun`. The Task then does the same, except that it has no identity to compare them with, because
gwflow already follows the file. Production never does this.

A run without any read above the cut-off still succeeds, with an empty uBAM and metrics of 0. The quality gate of the pipeline judges it.

### Quality of a read

The filter keeps a read if its mean Q-score is **at least** the cut-off. The mean Q-score is the value of the `qs` tag, which Oxford
Nanopore defines as the [mean basecall Q-score](https://software-docs.nanoporetech.com/dorado/latest/basecaller/sam_spec/).
Dorado [averages the error probabilities](https://software-docs.nanoporetech.com/dorado/latest/basecaller/qscore/), not the Q-scores, and
leaves out the first 60 bases of a longer read. Its option `--min-qscore` compares the same number.

The Task does not calculate the mean again from the base qualities. The file does not say where Dorado started to average, so the
result can differ from Oxford Nanopore's. In Dorado's own test outputs (release 2.2), the published formula gave the value of the tag
for 357 of 362 reads. The other 5 were averaged from their first base, and differed by up to 1.4. The plain mean of the
Q-scores is no substitute. It was up to 28 higher.

`validate` refuses a file with reads that have no `qs:f` tag.

## How files are read

[records.py](src/gwflow_ont_read_intake/records.py) reads uBAM with Python's own gzip support. uCRAM goes through
`samtools view --uncompressed` first, and then through the same code. `validate` starts samtools from this package's image,
and the Task finds it inside its container. Both use the same file, because the Task carries its text in the command.
It therefore uses only the standard library, and changing it starts a new attempt of every intake Task. The Task checks, measures, and
filters the reads in one pass, and samtools compresses the result at the same time.

Files are piped into the container, so no path has to be mounted there.

**Cost.** On a workstation, one process read 40 to 115 megabases per second from uBAM, and about 40 from uCRAM. The input was
one synthetic file of 51 megabases, so the 15 to 45 minutes that follow for 100 gigabases are an estimate. `validate --jobs` reads
several files at once. No process used more than 40 MB of memory in that run. Read names go to `TMPDIR`, at about 40 bytes for
each read, and are compared in 256 parts. The comparison took 32 MB of memory for 4 million names.

The Task needed 2.1 seconds with 4 cores for 200 synthetic megabases, from uBAM or uCRAM. That suggests 20 minutes for 100 gigabases, which
was not measured. No process used more than 30 MB of memory. The size of `reads.bam` is close to that of the delivered uBAM files, so
plan the results storage for it.

**References.** Unaligned reads are stored in CRAM without a reference, so none is needed. A file whose header lists
reference sequences is refused as aligned before any read is decoded, even if its reads are marked as unaligned. `REF_PATH` points nowhere,
so samtools never asks a server for a reference.

**Reads from an alignment.** Tools such as `samtools reset` remove the reference sequences, and give reads that look like those of a sequencer. `inspect` therefore also refuses

- a file whose header names `samtools reset`, `RevertSam`, or an aligner in a `@PG` line,
- a file with a tag that only aligners write, such as `NM`, `MD`, or `tp`, on any read,
- a file whose header names the downsampling of the benchmark, whatever its reads were before, and
- the [public runs](../../types/gwflow-ont-samples/README.md#public-reads) of the GIAB genomes, by the run ID in the read group.

A file without any of these traces is accepted. It would need another run ID, no history, and no such tags.

## Record digest

The digest identifies the reads of a run whatever the format, order, and number of its files. It is the sum of one
BLAKE2b hash for each read, modulo 2^256. A hash covers the name, flag, bases, qualities, and tags of a read. Tags are sorted, and an
integer counts by its value, because CRAM moves the RG tag and may store numbers in another size. The header, the mapping
quality, and the position are left out. It guards against accidents, not against forgery.

Dorado's own regression outputs gave the same digest as BAM and as CRAM (release 2.2, `Kit14_hac` and
`SUP_4mC_5mC_6mA`). On these files, the filter also kept the same reads as `samtools view -e '[qs]>=9'`, with the same tags.
No file written by MinKNOW has been tried.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) filters five synthetic reads with the cut-off in [profile.toml](example/profile.toml). `run.json` delivers them as two uBAM files, and
`run_as_ucram.json` as one uCRAM file. [make_reads.py](example/make_reads.py) writes them all again. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-read-intake` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-read-intake/images/runtime/envs/runtime
```
