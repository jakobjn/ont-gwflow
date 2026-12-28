# gwflow-ont-reference

The reference pipeline fetches the published files of a release, checks them, indexes the genome and the graphs, builds a panel of haplotypes
at hard loci and a table of related symptoms, and writes a bundle manifest. Everything except the genome is optional. Production and benchmark read references only
through that manifest.

## Build a release

1. Make a run directory with the three files of the [example](example): `workflow.py`, `site.toml` with the settings of
   your cluster, and `reference.json`, which defines the release. For the human genome, copy
   [GRCh38_GIABv3.json](definitions/GRCh38_GIABv3.json) as `reference.json`, and see [what it lacks](#the-human-genome).
   Every release needs its own name in `release`.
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
| `vg`, `vg_map`, `vg_split` | `vg/KEY/`, `vg_map/KEY/`, `vg_split/KEY/` | name of the graph and a digest. Only for a definition with a [pangenome graph](#add-a-pangenome-graph) |
| `locityper_kmers`, `locityper_db` | `locityper/KEY/` | `fasta` or name of the VCF, and a digest. Only for a definition with a [locus panel](#add-a-locus-panel) |
| `svanna_similarity` | `svanna/KEY/` | `hpo_json` and a digest. Only for a definition with [the diseases of each gene](#add-the-table-of-related-symptoms) |
| `windows` | `windows/KEY/` | `depth_regions` and a digest. Only for a definition with [windows for the depth](#the-windows-for-the-depth) |
| `samples` | `samples/KEY/` | `leave_one_out` and a digest. Only for a definition with [files for the benchmark](#add-files-for-the-benchmark) |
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
such reads. Production refuses reads from any other model. The definition of the human genome pairs `sup@v5.2.0` with DeepVariant's `ONT_R104`, and
[a person must decide whether this fits](../../tools/gwflow-ont-deepvariant/README.md#the-model-for-reads-of-version-5).

### The human genome

[GRCh38_GIABv3.json](definitions/GRCh38_GIABv3.json) has 90 sources of 69 GB in all: the genome and its pseudoautosomal regions, the regions for the depth windows, the bins of QDNAseq, the genes, the graphs of the HPRC, the panels of
the modules and of the contamination check, the databases for annotation, and the truth sets and strata of GIAB, whose names start with `benchmark_`. Every checksum is from the publisher.
Every file named `benchmark_stratum_…` is a stratum of the benchmark. The 15 files of the release are a choice from the 1.3 GB of GIAB's archive; add others in the same way.
Apart from the ten files behind the [depth windows](#the-windows-for-the-depth) and the genes, nothing has been fetched yet, and no human graph has been indexed.

[unconfirmed.json](definitions/unconfirmed.json) lists the sources that are still missing, each with the reason in `unconfirmed`. The pipeline does
not read it, and refuses such an entry. Once you have the missing facts, add them, remove `unconfirmed`, and move the entry to your `reference.json`.

`ont-reference verify` lists the sources whose license leaves clinical use open. Decide about those before you use them for patients.

### The windows for the depth

Production estimates the [karyotype](../../tools/gwflow-ont-karyotype) and the mean depth in windows, which the manifest names `depth_regions`. The pipeline makes them from sources of the
definition, if it has this section. Nobody has to supply a file.

```json
"depth_windows": {
  "included": ["benchmark_stratum_autosomes", "benchmark_stratum_chrX_nonPAR", "benchmark_stratum_chrY_nonPAR"],
  "excluded": ["depth_gaps", "depth_chrX_XTR", "…"],
  "window_size": 10000, "min_window_size": 2000
}
```

- `included` and `excluded` name sources with BED files, plain or compressed. What remains of the included regions is divided into equal windows of at most `window_size` bases. A stretch
  shorter than `min_window_size` gives none. Windows never overlap, and share no base with an excluded region.
- The Task fails if a file does not fit the genome, if an excluded file leaves nothing out, or if a chromosome gets no window. `summary.json` beside the windows has their number and
  length on each chromosome.

**The human definition** takes all regions from the [genome stratifications of GIAB, v3.6](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/README.md).
Their README says that the data "are freely available for reuse without embargo". Cite doi:10.1101/2023.10.27.563846. The included files have neither gaps nor pseudoautosomal regions. We ran the Task on the
real files, compared every checksum with that of the publisher, and got the same windows from a second program.

| Left out, one after the other | Mb left on chr1 to chr22 | On chrX | On chrY | Why |
| --- | --- | --- | --- | --- |
| Nothing | 2,756 | 152.1 | 23.6 | |
| The X-transposed and ampliconic regions | 2,756 | 146.3 | 10.5 | chrX and chrY share the first, and the second are copies within a chromosome |
| Segmental duplications | 2,613 | 140.6 | 8.7 | Reads map to several places. The genome also masks some of these. |
| Low mappability | 2,485 | 130.7 | 7.8 | The windows count only reads with a mapping quality of 20 or more |
| 15 kb on both sides of each gap | 2,482 | 130.5 | 7.5 | Satellites there collect reads. On chrY, this more than halved the windows in which a woman has reads, from 7.0% to 3.1%. |
| Stretches below 2 kb, which is what the windows cover | 2,353 | 120.9 | 6.5 | |

The windows keep tandem repeats and homopolymers. They hardly change the depth of long reads, but would cut the genome into small pieces. The choice of the regions changed the copies of a
real man and a real woman by 1 to 2% only. It decides how many single windows are wrong.

The 369,017 windows, by chromosome:

| Chromosome | Windows | Mb | Chromosome | Windows | Mb | Chromosome | Windows | Mb |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chr1 | 29,522 | 195.2 | chr9 | 14,551 | 97.6 | chr17 | 10,844 | 64.1 |
| chr2 | 30,658 | 212.4 | chr10 | 16,816 | 114.5 | chr18 | 9,616 | 68.4 |
| chr3 | 25,603 | 176.7 | chr11 | 16,943 | 114.8 | chr19 | 8,240 | 43.4 |
| chr4 | 24,154 | 168.3 | chr12 | 17,699 | 116.6 | chr20 | 8,113 | 54.2 |
| chr5 | 22,875 | 158.2 | chr13 | 12,285 | 86.8 | chr21 | 4,407 | 29.6 |
| chr6 | 22,326 | 151.3 | chr14 | 11,804 | 78.6 | chr22 | 4,726 | 27.9 |
| chr7 | 19,421 | 130.8 | chr15 | 10,214 | 67.8 | **chrX** | 18,624 | 120.9 |
| chr8 | 18,592 | 129.9 | chr16 | 9,929 | 65.4 | **chrY** | 1,055 | 6.5 |

### Add an SV graph

The minigraph arm of the benchmark needs an SV graph in rGFA format. Add it as the source `minigraph_gfa`. It can stay compressed. To also
make the index for the projection to GRCh38, add a section for it:

```json
"minigraph": {"contig_prefix": "GRCh38#0#"}
```

`contig_prefix` is what the graph puts before the names of the reference contigs. [gwflow-ont-minigraph](../../tools/gwflow-ont-minigraph)
explains the check of the contigs and the files, which the manifest names `minigraph_xg`, `minigraph_segments`, and `minigraph_contigs`.
`site.toml` then needs `[resources.minigraph]`, and a development build also the image `minigraph`. The tests run on made-up graphs only.

### Add a pangenome graph

The production pipeline [looks at calls again](../../tools/gwflow-ont-graph-genotype) on a graph in GBZ format, and the vg arm of the benchmark aligns
to it. Add it as the source `vg_graph`. The pipeline then also makes these files, and fails if the GRCh38 paths of the graph do not fit the FASTA.

| Files | For |
| --- | --- |
| `vg_distances`, `vg_minimizers`, `vg_zipcodes` | Aligning long reads to the whole graph, for the second look |
| `vg_haplotypes` | Making a smaller graph for each sample, for the vg arm |
| `vg_samples` | The list of the samples in the graph |
| `vg_graph_chr1` to `vg_graph_chr22`, `vg_graph_chrX`, `vg_graph_chrY` | Genotyping one chromosome at a time. Each absent chromosome has a marker. |

Build a new bundle from an older definition before using it with this version of production or the benchmark. Each graph is split once per build.
The parts of the leave-one-out graph have the prefix `loo_`. The two sets stay separate.

[gwflow-ont-vg-giraffe](../../tools/gwflow-ont-vg-giraffe/README.md#the-graph) states what the graph must look like. `site.toml` needs
`[resources.vg]` and `[resources.vg_split]`. For a development build, set `vg` in `[images]` to the image of `gwflow-ont-vg-giraffe`
and `vg_split` to the image of `gwflow-ont-graph-genotype`. These limits for splitting are estimates. We have tested only synthetic graphs.

```toml
[resources.vg_split]
cores = 1
memory = "100g"
walltime = "04:00:00"
```

### Add a locus panel

Locityper genotypes hard loci with the haplotypes of a pangenome. Add the variants of the graph as `pangenome_vcf`, and a BED file with the loci as
`locityper_loci`. The pipeline then makes the panel, `locityper_db`, and the k-mer counts of the genome, `locityper_kmers`.
[gwflow-ont-locityper](../../tools/gwflow-ont-locityper#the-inputs) states what the files must look like. `site.toml` needs
`[resources.locityper]`, and a development build also the image `locityper`. This has been run with the real Locityper on a synthetic genome only.

### Add the table of related symptoms

[SvAnna](../../tools/gwflow-ont-svanna) orders structural variants by the symptoms of the patient, and reads a table of all pairs of symptoms that have something in common. The table depends on the ontology and not on a sample, so production never makes it.
The human definition already has three of its four sources: `hpo_json`, `hpo_annotations`, and `gene_names`. Add NCBI's `mim2gene_medgen` as `mim2gene`, and the pipeline makes the table, `svanna_similarity`. Without `mim2gene` it makes none, and SvAnna does not run in production.
NCBI replaces that file every day and publishes no checksum, so [the laboratory has to keep one copy](#the-human-genome).

`site.toml` needs `[resources.svanna]`, and a development build also the image `svanna`. **Nobody has made the whole table here. The default of 48 GB and 12 hours is a guess**, because 3 GB were not enough. A test makes the table of eight invented symptoms with the real SvAnna.

A release can have any of these parts. `site.toml` may keep the settings for a part that a release lacks.

### Add files for the benchmark

A benchmark is too good if its samples are in the graph that their reads are aligned to. So the benchmark reads its own graphs and its own
panel, which leave those samples out. Their names start with `loo_`, and production must never read a file with such a name.

1. Add `loo_vg_graph`, `loo_minigraph_gfa`, and `loo_pangenome_vcf`, or some of them. The HPRC publishes them as its `-eval` graphs.
2. List every sample in these files in the section `leave_one_out`, as the files name them, and with the reference genomes.

```json
"leave_one_out": {"samples": ["GRCh38", "CHM13", "HG00097", "HG00099"]}
```

The pipeline indexes these files, and builds `loo_locityper_db`, with the same code and settings as for production. There is no other place for a setting.
It refuses a sample at two points:

- **When gwflow loads the workflow,** it refuses a list with a benchmark sample, or a relative of one.
  [benchmark_samples.json](src/gwflow_ont_reference/benchmark_samples.json) has their names, and the document that states each relation.
  It covers HG001 to HG007 and NA19240.
- **In the Task `samples`,** it reads the samples from the files themselves, and fails if one is not in the list, or if a graph has the Y chromosome of
  T2T-CHM13v2.0, which is that of HG002. Without this Task there is no manifest. Its result is in the bundle as `loo_samples`.

If the Task names something unexpected that is not a sample, add it to the list after you have made sure what it is.
Parakit's graph of the RCCX locus does not need this. It has 41 samples of the HPRC, and none of them is in the list.

## Test a checkout

Run `./dev check gwflow-ont-reference` from the repository root. `run_local.py` executes the example with the real tools and
compares the results with [fixtures/reference](../../../fixtures/reference). `test_leave_one_out.py` runs the real tools on a synthetic
pangenome of three samples, and `test_symptoms.py` the real SvAnna on an invented ontology. The other tests only plan.
