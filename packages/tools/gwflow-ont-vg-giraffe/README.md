# gwflow-ont-vg-giraffe

Five Tasks that align nanopore reads to a pangenome graph with vg 1.79.0, KMC 3.2.4, and samtools 1.25. The result is an ordinary BAM
file with positions on GRCh38. [gwflow-ont-align-vg](../../composites/gwflow-ont-align-vg) joins the three Tasks of a sample.

| Task | Runs | Retains |
| --- | --- | --- |
| `vg_index` | Once for each graph | `haplotype_index` (`graph.hapl`), from which haplotypes are sampled, and `samples` (`samples.tsv`), which lists each sample in the graph with its contigs |
| `giraffe_index` | Once for each graph | `distances` (`graph.dist`), `minimizers` (`graph.longread.withzip.min`), and `zipcodes` (`graph.longread.zipcodes`), with which `vg giraffe` aligns long reads to the whole graph |
| `kmc_count` | For each sample | `kmers` (`kmers.kff`), the counts of the 29-mers in all runs |
| `vg_haplotypes` | For each sample | `graph` (`sampled.gbz`), with GRCh38 and the haplotypes that fit the sample best |
| `giraffe_surject` | For each sample | `bam` and `bai` (`alignment.bam`), sorted by position |

Every Task also retains `versions` (`versions.json`). `bam` and `bai` are the files of an `AlignedSample`, as they are for
`minimap2_align`, so callers take either.

## The graph

`GraphReference` holds a graph in GBZ format and the FASTA index (`.fai`) of the bundle's GRCh38 reference. The graph must be linear along its
chromosomes, as the Minigraph-Cactus graphs of the HPRC are, and its reference sample must be called `GRCh38`. `vg_index`, `giraffe_index`,
and `giraffe_surject` compare the GRCh38 paths with the reference, and stop if a contig is absent or too short. A contig that only the reference
has, such as a decoy, is fine: it stays in the header, and no read aligns there.

The names and lengths are all that is compared. If the bundle's FASTA masks regions that the graph does not, reads can align in the masked regions.

The k-mer length is fixed at 29 in this package. vg accepts counts of another length without an error, although
they cannot match its index.

## The alignment

- **Header.** It lists the contigs of the reference in the order of its FASTA file, without vg's prefix `GRCh38#0#`.
- **Read groups.** Each run has one, which is the first read group in its file with `SM` changed to the sample key. Only its ID appears on a
  command line. The other fields, such as the sample ID in `LB`, stay in a file, because other users of a compute node can read command lines.
- **Tags.** Every record has all the tags of the delivered read, such as `MM`, `ML`, and `MN`. vg copies them, except `RG`, which it drops.
  `RG` therefore passes through vg under the name `rg`. vg writes floating-point tags with 6 digits, so `qs:f:14.123456` becomes `14.1235`.
- **Unaligned reads** stay in the file.
- **Runs without reads** are accepted, and a sample without any gives an alignment with only a header. vg cannot sample from an empty
  count file, so such a sample gets the counts of one made-up sequence.
- **One record for each read.** Secondary and supplementary alignments are left out. vg 1.79.0 finds no supplementary ones with the preset
  `r10`: in our tests, `--supplementary` changed nothing in SAM, GAF or GAM output, and `vg surject --supplementary` then had nothing to
  split. A deletion up to about the length of the read, and a duplication of 3 kb, were in the CIGAR string. Reads across a longer deletion,
  an inversion or a translocation were soft-clipped, without an `SA` tag. **A caller that needs split reads finds none here.**
  `--no-align-from-chains` does give supplementary records, with all bases and tags. But it soft-clipped the reads across deletions of 3 to
  13 kb, with a mapping quality of 3, and it still did not split a read with equal halves on two chromosomes.

`giraffe_surject` maps with the preset `r10`. The two other mapping options only state what vg does by default: one record for each read.
Mapping and surjection are one step, which gave the same records as a separate `vg surject` of the same reads.

KMC counts from FASTA, although it can read BAM. KMC 3.2.4 hung on a uBAM file with a read of 1 Mb, and failed on one of 4 Mb.

## Parameters and resources

`SamplingParameters.num_haplotypes` has no default, because it belongs to the science profile of a pipeline. vg advises at least 20x
[coverage](https://github.com/vgteam/vg/wiki/Haplotype-Sampling) for sampling.

`CountResources.kmc_memory` is what KMC itself may use, in GB. It is part of the command, so changing it starts a new attempt. `memory` must be
clearly larger, because KMC says that it can exceed its limit outside its strict mode, which this Task does not use.
Sorting takes at most 8 GB of the memory of `giraffe_surject`.

**The default resources are guesses for a human genome.** Neither vg nor KMC documents figures that we could use.

**Tested** with the real tools on a synthetic graph of 39,500 bases and six haplotypes, and on synthetic reads. No Task has been run on a
human graph or on real reads, and the contig names of the HPRC graph have not been checked.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) runs all four Tasks on a synthetic graph and two runs, with the settings in
[profile.toml](example/profile.toml). [make_example.py](example/make_example.py) writes its data again.

## Test a checkout

Run `./dev check gwflow-ont-vg-giraffe` from the repository root. It installs this package and builds its image,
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
./dev lock packages/tools/gwflow-ont-vg-giraffe/images/runtime/envs/json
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
