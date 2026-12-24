# Tiny reference bundle

A finished bundle for tests that need a reference. Load `bundles/tiny_1/bundle.json`. Do not edit the files by hand.

| Contig | Content |
| --- | --- |
| `chr20` | 200,000 bases. The first 100,000 are N, and the rest is the real sequence. Coordinates are therefore those of GRCh38. |
| `chrM` | All 16,569 bases |

GIAB's HG002 benchmark v4.2.1 has about 230 small variants in `chr20:100001-200000`, and nearly 98% of it is in the benchmark regions.

**Source.** [GRCh38-GIABv3](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz)
from the Genome in a Bottle Consortium. The sequences are identical to NCBI `NC_000020.11:100001-200000` and `NC_012920.1` (compared on 2026-12-24).

**License.** GIAB's [README](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/README_GIAB_Mapping_References.md)
states CC0, with the NIST data use policy. It asks for acknowledgment of NIST.

## Rebuild

1. `fixtures/reference/make_fasta.sh packages/pipelines/gwflow-ont-reference/example/downloads/tiny.fa.gz` reads only the
   two regions from the source. The decompressed SHA-256 must be
   `04262e0b3e37dc1fb1300ed5bd170367e8e9a6a30b9bc6df9a79c4a3f99b5625`. Another gzip version can change the compressed file,
   and then its checksum in the example's `reference.json` changes too.
2. Run `./dev install`, then `.env/bin/python packages/pipelines/gwflow-ont-reference/tests/integration/run_local.py --workdir DIRECTORY`
   with a new directory. It stops at the comparison with the old bundle.
3. Copy `DIRECTORY/results/` over this directory, and remove what is no longer in it. The index is in `indexes/fasta.DIGEST/`. Rename
   that directory to `indexes/tiny_1/`, and change the three paths in `bundle.json` too. The other tests use this name.
