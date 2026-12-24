# gwflow-ont-read-intake

Reads delivered uBAM and uCRAM files, for the `validate` command and for the intake Task. samtools 1.25, Python 3.12.

| Name | What it does |
| --- | --- |
| `read_intake(run=, resources=, image=)` | The Task. It declares the run as one Logical input, reads its files again, and fails unless their records match the identity that `validate` stored. It retains `records.json` and `versions.json`. |
| `inspect(path, ...)` | Checks one file in a single pass: format, end-of-file marker, SHA-256 checksum, alignment, read groups, and methylation tags |
| `name_writer`, `repeated_names` | Find read IDs that occur twice, in one file or in several |
| `samtools_command(image)` | Runs samtools from the image outside a Task |

The Task does not filter reads or write a uBAM yet.

## How files are read

[records.py](src/gwflow_ont_read_intake/records.py) reads uBAM with Python's own gzip support. uCRAM goes through
`samtools view --uncompressed` first, and then through the same code. `validate` starts samtools from this package's image,
and the Task finds it inside its container. Both use the same file, because the Task carries its text in the command.
It therefore uses only the standard library, and changing it starts a new attempt of every intake Task.

Files are piped into the container, so no path has to be mounted there.

**Cost.** On a workstation, one process read 40 to 115 megabases per second from uBAM, and about 40 from uCRAM. The input was
one synthetic file of 51 megabases, so the 15 to 45 minutes that follow for 100 gigabases are an estimate. `validate --jobs` reads
several files at once. No process used more than 40 MB of memory in that run. Read names go to `TMPDIR`, at about 40 bytes for
each read, and are compared in 256 parts. The comparison took 32 MB of memory for 4 million names.

**References.** Unaligned reads are stored in CRAM without a reference, so none is needed. A file whose header lists
reference sequences is refused as aligned before any read is decoded, even if its reads are marked as unaligned. `REF_PATH` points nowhere,
so samtools never asks a server for a reference.

## Record digest

The digest identifies the reads of a run whatever the format, order, and number of its files. It is the sum of one
BLAKE2b hash for each read, modulo 2^256. A hash covers the name, flag, bases, qualities, and tags of a read. Tags are sorted, and an
integer counts by its value, because CRAM moves the RG tag and may store numbers in another size. The header, the mapping
quality, and the position are left out. It guards against accidents, not against forgery.

Dorado's own regression outputs gave the same digest as BAM and as CRAM (release 2.2, `Kit14_hac` and
`SUP_4mC_5mC_6mA`). No file written by MinKNOW has been tried.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) reads five synthetic reads. `run.json` delivers them as two uBAM files, and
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
