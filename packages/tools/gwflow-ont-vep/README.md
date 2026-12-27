# gwflow-ont-vep

States the effect of each variant of one sample on the genes of GENCODE, with its HGVS names. It uses [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) 116.3 without a network, without a database, and without the cache of Ensembl.

`vep(callset=, genome=Genome(fasta=, fai=, genes_gff3=), parameters=VepParameters(distance=), resources=, image=)` retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result) with the name `vep`, and `versions`.

| Input | Content |
| --- | --- |
| `callset` | The [integrated callset](../../types/gwflow-ont-integrated-callset). Only its VCF file is read. |
| `genome` | The genome with its index, and a GFF3 file of GENCODE. The genome needs every contig of the genes, under the same name. |
| `distance` | How many bases before and after a transcript belong to it. With the 5,000 of VEP, nearly every variant of chrM has all of its genes. |

## Which transcript a name uses

Each line has every transcript of the file, and `choice` says which one a reader should take: MANE Select, then MANE Plus Clinical, then the canonical one of Ensembl. MANE has no transcripts for chrM and for most genes without a protein.

- `hgvsc` and `hgvsp` belong to the `transcript_id` beside them, with its version. A name of more than 200 characters is left out, because it holds an inserted sequence.
- HGVS puts a change in a repeat at the last possible place of the transcript, and VCF at the first one of the contig. `hgvs_offset` is the distance.
- The name of a protein change is in brackets, as in `p.(Asp91Ala)`, because nobody looked at the protein.

## Genes from a file instead of the cache

VEP reads the same GENCODE file as the rest of the pipeline. So `genes.tsv` of the callset and the names here always have the same genes. The cache of Ensembl is larger, and its publisher states no checksum that identifies it.

**What is missing without the cache:** SIFT, PolyPhen, regulatory elements, and known identifiers such as those of dbSNP. The result says so. Frequencies and ClinVar come from [gwflow-ont-known-variants](../gwflow-ont-known-variants).

## What happens to a record

Every record of the callset is in the result: annotated, looked at without an effect, or left out with the reason.

| Record | What VEP gets |
| --- | --- |
| On a contig without genes | Nothing. The result has `not_given`. |
| With the tier `check` or without a genotype | The same as any other one. VEP reads no genotype. |
| `<DEL>`, `<DUP>`, `<INV>` | The type and the last base, also above the usual limit of 10 million bases |
| An insertion | Its sequence up to 10,000 bases, so that VEP can tell the reading frame. Of a longer one it gets only the place. |
| An insertion with `DUPLICATED` | The same, and as a record of its own the duplication of these bases. So the insertion of a second copy of an exon has an effect on the exon, also if its place is in an intron. |
| A breakend | Both of its ends as records of their own |
| `*` as the allele | The same, but VEP has no answer. The result has `no_answer`. |

Four things that VEP 116.3 does not say, found with real runs:

- **It has the genetic code of mitochondria only for a contig with the name `MT`.** With `chrM`, the change m.3564A>G is called a lost stop codon, although it changes no amino acid. So all contigs get their names of Ensembl for VEP, and the result has those of the callset.
- **It loses genes at random if a breakend has its mate on another contig.** VEP keeps the transcripts of the last block of variants, and compares some of them with the range of a random contig of the next block. In 10 of 15 runs of one file, 5 variants near such a breakend had no gene. So VEP never gets
  two contigs in one record. The hash seed of Perl is fixed too, so that the same input gives the same result.
- **It spreads an insertion with `SVLEN` over so many bases of the genome**, and names genes that the insertion does not touch. So it gets no `SVLEN`.
- **Its option `--offline` asks for a cache.** Without `--cache` and `--database`, VEP switches to its offline mode itself and writes that into its messages. The Task fails if this message is missing.

## Resources

74,397 invented small variants on chromosome 21 took 50 seconds with 4 processes and 590 MB. So 5 million should take about an hour. No real sample was annotated yet, and structural variants over many genes need more memory.

## License

VEP has the Apache License 2.0. Ensembl [puts no restrictions](https://www.ensembl.org/info/about/legal/disclaimer.html) on its data and software, and says that parts can have terms of third parties. No plugin is used. GENCODE calls its files open access and names no license.

## Privacy

The files hold findings, and other users get no access to them. A message of VEP can hold a variant, so the messages stay in the work directory.

## Test a checkout

Run `./dev check gwflow-ont-vep` from the repository root. The tests run the real VEP in containers without a network, on GRCh38 and GENCODE 50 for SOD1, KCNE1, and the whole mitochondrial genome. See the repository's [contributor instructions](../../../AGENTS.md).
