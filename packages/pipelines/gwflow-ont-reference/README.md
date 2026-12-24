# gwflow-ont-reference

The reference pipeline fetches the published files of a release, checks them, indexes the genome, and writes a bundle
manifest. Production and benchmark read references only through that manifest.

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
| `minimap2` | `indexes/RELEASE/` | release |
| `minigraph` | `minigraph/RELEASE/` | release. Only for a definition with an [SV graph](#add-an-sv-graph) |
| `bundle` | `bundles/RELEASE/` | release |

A later release in the same run directory reuses every unchanged source, and builds its own indexes. The earlier release stays valid.
To move a bundle, move the whole results directory, because the paths in the manifest are relative.

## Define a release

Each entry of `sources` gets a name in the manifest. `fasta` is required and must end up uncompressed.

| Field | Meaning |
| --- | --- |
| `file` | File name in `downloads/`. The retained name is the same, without `.gz` if `decompress` is true. |
| `checksum` | `md5:` or `sha256:` and the checksum of the file as published. Take it from the publisher, not from your own download. |
| `url`, `note` | Where the file comes from. At least one is required. |
| `version`, `license` | Recorded in the manifest. For a database, this is the database version. |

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

## Test a checkout

Run `./dev check gwflow-ont-reference` from the repository root. `run_local.py` executes the example with the real tools and
compares the results with [fixtures/reference](../../../fixtures/reference). The other tests only plan.
