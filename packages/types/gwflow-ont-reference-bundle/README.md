# gwflow-ont-reference-bundle

The manifest of a reference bundle: which files belong to a release, where each came from, and which basecall
models the release accepts. The document follows
[reference-bundle.schema.json](src/gwflow_ont_reference_bundle/reference-bundle.schema.json).

| Part | Content |
| --- | --- |
| `files` | Every file by name, with its path, size, and SHA-256. A fetched file has a `source` with version, license, and published checksum. `clinical_use` is in it only if the license leaves that use `unclear` or makes it `forbidden`, and the `note` then says why. A built file has `built_by` with the tool and its version. |
| `basecall_models` | The accepted pairs of `basecall` and `modified` model, each with `caller_models`: the model that every caller uses for such reads. |

Paths start at the directory of the manifest, so a results tree can be moved as a whole. The names in use are `fasta`,
`fai`, `dict`, and `minimap2_index`. A release with an SV graph also has `minigraph_gfa`, `minigraph_xg`, `minigraph_segments`, and
`minigraph_contigs`. A release with a pangenome graph also has `vg_graph`, `vg_haplotypes`, `vg_samples`,
`vg_distances`, `vg_minimizers`, and `vg_zipcodes`. Production needs all of these but `vg_haplotypes` and `vg_samples`.
A release with a locus panel also has `pangenome_vcf`, `locityper_loci`, `locityper_kmers`, and `locityper_db`.
The callers read `par_regions`, a BED file with the pseudoautosomal regions of chrX and chrY. Production needs it for a reference with these chromosomes.
The production pipeline judges an alignment with `contamination_ud`, `contamination_mu`, `contamination_bed`, and `depth_regions`. Without them, it
[does not assess](../../composites/gwflow-ont-gated-alignment/README.md#checks-that-cannot-run) what they are for. The reference pipeline
[makes `depth_regions`](../../pipelines/gwflow-ont-reference/README.md#the-windows-for-the-depth) from the files whose names start with `depth_`, and from three strata of the benchmark, of which production
reads only the result.
QDNAseq and CNVpytor call copy-number variants with `qdnaseq_bins` and `par_regions`. Without its file, a caller does not run, and the [callset](../../composites/gwflow-ont-cnv-evidence) says so.

Two prefixes keep files for the benchmark apart, and production must not read them. `loo_` comes before the name of a graph, a panel, or
a file made from them, if the benchmark samples are left out, as in `loo_vg_graph`. `loo_samples` lists the samples in those files. `benchmark_` comes
before truth sets and strata, as in `benchmark_HG002_small_vcf`. The names of the other panels and databases are in
[the definition for the human genome](../../pipelines/gwflow-ont-reference/definitions/GRCh38_GIABv3.json).

`ReferenceBundle.from_document` checks a document and reports every problem at once. It never opens the files.
`load_bundle` in [gwflow-ont-reference-fetch](../../tools/gwflow-ont-reference-fetch) also checks those.
`bundle.path("fasta")` gives the absolute path that a Task takes as input, and `bundle.files["minimap2_index"].parameters` what
the file was built with.

`schema_problems` checks the JSON Schema keywords that this schema uses, and rejects a schema with any other keyword.
Replace it with a JSON Schema library when the frontend environment gets one.

## Test a checkout

Run `./dev check gwflow-ont-reference-bundle` from the repository root. This package has no Task, so its behavior is
tested in [gwflow-ont-reference](../../pipelines/gwflow-ont-reference/tests/integration/test_reference.py).
