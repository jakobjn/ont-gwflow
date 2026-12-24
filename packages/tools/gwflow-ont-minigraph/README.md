# gwflow-ont-minigraph

Three Tasks that align nanopore reads to an SV graph with minigraph 0.21, and project the result to GRCh38 with vg 1.79.0. An SV graph
holds a reference genome and the large variants of other genomes. The projection is a pilot, and nothing else here needs it.

## Index a graph

`minigraph_index` prepares a graph for the projection. minigraph itself needs no index. The Task takes:

- `gfa`: the graph in rGFA format, as minigraph writes it, plain or compressed with gzip.
- `fai`: the FASTA index of the reference that every result refers to.
- `IndexParameters(contig_prefix)`: what the graph puts before the names of the reference contigs. The graphs of the Human Pangenome
  Reference Consortium that Minigraph-Cactus writes use `GRCh38#0#`.

| Output | File |
| --- | --- |
| `xg` | `graph.xg`, the graph with the reference contigs as paths |
| `segments` | `graph.segments.tsv`, the first node and the length of each segment of the graph |
| `contigs` | `graph.contigs.tsv`, the reference contigs of the graph |
| `versions` | `versions.json` |

The Task stops if a reference contig of the graph does not have the same name and length in `fai`. The reference may have more contigs.

The index cuts the segments into nodes of at most 1,024 bases. vg copies a whole node for each difference between a read and the graph, so
with segments of millions of bases, 200 reads did not finish in 460 seconds of CPU time.

## Align a sample to the graph

`minigraph_align` takes `SampleReads` of [gwflow-ont-samples](../../types/gwflow-ont-samples), the graph, and
`AlignParameters(preset)`. The only preset for long reads is `lr`.

| Output | File |
| --- | --- |
| `gaf` | `graph.gaf.gz`, the alignment in the order of the reads. It names the segments of the graph (`--vc`), and lacks the reads that did not align. |
| `metrics` | `metrics.json`, how the reads align to the graph |
| `versions` | `versions.json` |

The metrics count `reads`, `bases`, `aligned_reads`, `aligned_bases`, `split_reads` (with more than one alignment), `matches`, and
`alignment_columns`. `by_mapping_quality` gives the aligned reads and their bases for each mapping quality.

## Project the alignment to GRCh38

`gaf_projection` takes the same reads, the GAF, a `GraphIndex` with the outputs of `minigraph_index`, and `fai`.

| Output | File |
| --- | --- |
| `bam`, `bai` | `alignment.bam`, sorted by position, and `alignment.bam.bai`. These are the files of an `AlignedSample`. |
| `metrics` | `projection.json`: how many reads there are, how many align to the graph and to GRCh38, and the supplementary alignments |
| `versions` | `versions.json` |

- **All reads are kept.** A read that lies entirely in sequence that GRCh38 lacks aligns to the graph, but is unmapped here.
- **Tags.** Every record has all the bases and all the tags of its read, such as `MM` and `ML`. A GAF has neither, so the Task takes them from
  the uBAM files. It compares a checksum of each read before and after vg.
- **Read groups.** Each run has one, which is the first read group in its file with `SM` changed to the sample key. It goes into the header
  through a file, because every user of a shared node can read the arguments of a process.
- **Secondary alignments** are left out.
- **Runs without reads** are accepted. A sample without reads gives an alignment with only a header.

The result differs from that of minimap2 in three ways. minigraph leaves out up to 27 bases at each end of an alignment, and they stay
soft-clipped. The records have no `NM` and `MD` tags. The mapping quality is that of the alignment to the graph.

**Resources.** The defaults of the factories are estimates for a human genome, and nobody has measured them. Sorting takes 1 GB for each of up to 4 threads.

**Tested** with the real tools on synthetic graphs and reads. The largest test had 1,000 reads of 15,000 bases with 1.5% errors and a graph of 5
million bases. Every read got the right strand, and a start within 3 bases of the right one. The Tasks have not been run on a human graph or on real reads.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) runs all three Tasks on a tiny graph and two runs, with the settings in
[profile.toml](example/profile.toml). [make_files.py](example/make_files.py) writes the graph and the reads again.

## Test a checkout

Run `./dev check gwflow-ont-minigraph` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

All targets share one Apptainer image. The starter has one Conda environment
in [envs/runtime](images/runtime/envs/runtime). Add another when tools need
incompatible dependencies. Each directory under `images/runtime/envs/` maps
to `/opt/conda/envs/<directory>` in the image. Use a lowercase letter followed
by lowercase letters, digits, underscores, or hyphens.

For example, to add a separate environment for jq, create
`images/runtime/envs/json/environment.yml` with these contents.

```yaml
name: json
channels:
  - conda-forge
  - nodefaults
dependencies:
  - jq
```

Write the explicit SHA-256 lock on x86-64 Linux, from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-minigraph/images/runtime/envs/json
```

Review and commit both files. The build copies the entire `envs/` directory
into the public image and installs from the locks. Keep credentials, private
channels, and unrelated files out of this directory.

Use `micromamba run -p` in each target's tracked command. This activates the
chosen environment for the command and its child processes, including any
package activation scripts. The image sets no global default. For example, with
`input.json` staged and `output.json` declared as an output, use

```python
target << "micromamba run -p /opt/conda/envs/json jq -S . input.json > output.json"
```

For a pipeline, run the whole shell under one activation so every stage
uses the same environment. Enable `pipefail` to propagate failures.

```python
import shlex

pipeline = "jq -c '.[]' input.json | jq -s . > output.json"
target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/json",
                      "bash", "-euo", "pipefail", "-c", pipeline])
```

Add a probe such as `micromamba run -p /opt/conda/envs/json jq --version` to `%test` in
[Apptainer.def](images/runtime/Apptainer.def). Update the sample probe and
Task if you rename or remove `runtime`.

Rebuild and [test the checkout](#test-a-checkout). CI verifies each embedded
lock and the installed packages in its own prefix. Changing any environment
changes the fingerprint of the shared image.
