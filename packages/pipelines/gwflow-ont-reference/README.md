# gwflow-ont-reference

The reference pipeline fetches the published files of a release, checks them, indexes the genome and up to two optional graphs, and
writes a bundle manifest. Production and benchmark read references only through that manifest.

## Build a release

1. Make a run directory with the three files of the [example](example): `workflow.py`, `site.toml` with the settings of
   your cluster, and `reference.json`, which defines the release. For the human genome, copy
   [GRCh38_GIABv3.json](definitions/GRCh38_GIABv3.json) as `reference.json`. Every release needs its own name in `release`.
2. If the cluster nodes have no internet access, run `ont-reference download` in the run directory, on a node that has it.
   It puts every source in `downloads/`, and the jobs then use these copies. Skip this step if the nodes have access.
   A source without a `url` is a file that you put in `downloads/` yourself, in both cases.
3. Preview with `gwflow run --dry-run --details`, then submit with `gwflow run`. Do not edit `reference.json` while a
   download is running.
4. When all jobs are done, run `ont-reference verify results/bundles/RELEASE/bundle.json`. It reads every file, and
   lists each one that does not match the manifest. Afterwards you can delete `downloads/`.

If a job without internet access fails, do step 2 and run `gwflow run` again.

| Task | Result directory | Key |
| --- | --- | --- |
| `fetch` | `files/KEY/` | source name and the start of its checksum |
| `minimap2` | `indexes/KEY/` | `fasta` and a digest |
| `minigraph` | `minigraph/KEY/` | name of the graph and a digest. Only for a definition with an [SV graph](#add-an-sv-graph) |
| `vg` | `vg/KEY/` | name of the graph and a digest. Only for a definition with a [pangenome graph](#add-a-pangenome-graph) |
| `bundle` | `bundles/RELEASE/` | release |

The digest covers the checksums of the sources, the parameters, and the version of the package that builds the files.

### Extend a release

Change `reference.json`, give it a new name in `release`, and run `gwflow run` in the same run directory. Only a new or changed source
is fetched, only the builds that read it run again, and the release gets its own manifest. The earlier release stays valid.
`gwflow run --dry-run --details` shows this before anything is submitted.

To move a bundle, move the whole results directory, because the paths in the manifest are relative.

## Define a release

Each entry of `sources` gets a name in the manifest. `fasta` is required and must end up uncompressed.

| Field | Meaning |
| --- | --- |
| `file` | File name in `downloads/`. The retained name is the same, without `.gz` if `decompress` is true. |
| `checksum` | The checksum of the file as published, for example `md5:` and the digits. [These forms](../../tools/gwflow-ont-reference-fetch#checksums) are possible. Take it from the publisher, not from your own download. |
| `url`, `note` | Where the file comes from. At least one is required. |
| `version`, `license` | Recorded in the manifest. For a database, this is the database version. |
| `clinical_use` | `unclear` or `forbidden`, if the license does not plainly allow clinical use. The `note` must then say why. `ont-reference verify` lists these files, and a person decides about them. |

`basecall_models` lists the accepted pairs of basecall and modified-base models, each with the model that every caller uses for
such reads. Production refuses reads from any other model.

GRCh38-GIABv3 itself has not been fetched or indexed yet. Its checksum is the MD5 that GIAB publishes.

### Add an SV graph

The minigraph arm of the benchmark needs an SV graph in rGFA format. Add it as the source `minigraph_gfa`. It can stay compressed. To also
make the index for the projection to GRCh38, add a section for it:

```json
"minigraph": {"contig_prefix": "GRCh38#0#"}
```

`contig_prefix` is what the graph puts before the names of the reference contigs. [gwflow-ont-minigraph](../../tools/gwflow-ont-minigraph)
explains the check of the contigs and the files, which the manifest names `minigraph_xg`, `minigraph_segments`, and `minigraph_contigs`.
`site.toml` then needs `[resources.minigraph]`, and a development build also the image `minigraph`. The tests run on made-up graphs only.
No definition here has a human graph yet.

### Add a pangenome graph

The vg arm of the benchmark needs a graph in GBZ format. Add it as the source `vg_graph`. The pipeline then also makes the haplotype index,
which the manifest names `vg_haplotypes`, and fails if the GRCh38 paths of the graph do not fit the FASTA.
[gwflow-ont-vg-giraffe](../../tools/gwflow-ont-vg-giraffe/README.md#the-graph) states what the graph must look like. `site.toml` needs
`[resources.vg]`, and a development build also the image `vg`. This has been run with the real vg on a synthetic graph of 39,500 bases,
but not on a human graph.

A release can have both graphs, one, or none. `site.toml` may keep the settings for a graph that a release lacks.

## Test a checkout

Run `./dev check gwflow-ont-reference` from the repository root. `run_local.py` executes the example with the real tools and
compares the results with [fixtures/reference](../../../fixtures/reference). The other tests only plan.
