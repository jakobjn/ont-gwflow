# gwflow-ont-known-variants

Says for each variant of one sample how often long-read and short-read collections have it, and what ClinVar says about it. It is a Python program of this package, and reads the published files as they are.

`known_variants(callset=, collections=Collections(...), parameters=MatchParameters(max_distance=, min_size_ratio=, min_overlap=), resources=, image=)` retains the two files of an [annotation result](../../types/gwflow-ont-annotation-result) with the name `known_variants`, and `versions`.
[gwflow-ont-ranked-candidates](../../types/gwflow-ont-ranked-candidates#its-frequencies) explains every field and state of a frequency.

| Field of `Collections` | Reads | Compared with | How it counts |
| --- | --- | --- | --- |
| `colorsdb_small_vcf` | Long | Small variants | CoLoRSdb 1.2.0: 1,427 people. A man has one allele on chrX outside of the pseudoautosomal regions. A variant that only one chromosome has is not in the file. |
| `gnomad_small_vcf` | Short | Small variants | gnomAD 4.1 genomes, in the smaller file that is described below. It has no chrM. |
| `colorsdb_sv_vcf` | Long | Structural variants | As above. It calls a duplication an insertion. |
| `ont1000g_sv_vcf` | Long | Structural variants | 908 samples of the 1000 Genomes Project with Oxford Nanopore reads. It has no chrY, no chrM, and no inversions. A complex change counts as a deletion or an insertion of its net length. |
| `gnomad_sv_vcf` | Short | Structural and copy-number variants | gnomAD-SV 4.1. It has no chrM. For a `<CNV>` it knows only how many copies each person has, so there `unit` is `people`. |
| `clinvar_vcf` | | All records with a sequence | The classification as ClinVar has it, with its review status |

Each file can be missing. Then the result has `not_used` for it.

## When a variant is the same

- **A small variant** needs the same place and the same alleles. The callset and all of these files are normalized: moved to the left, with one alternative allele in each record.
- **A structural variant** has other ends in every collection. It is similar to one of the same type if both ends are at most `max_distance` apart and the shorter one has at least `min_size_ratio` of the length of the longer one, or if they cover at least `min_overlap` of each other.
  An insertion is similar to a duplication if it is anywhere along the sequence that is there twice. An insertion with `DUPLICATED` is compared as a duplication of these bases.
- The most similar record is given, and `others` has the number of the rest. A record that the database marks as unreliable comes after every other one.
- An insertion is compared by its place and length, and not by its sequence. The result says so.
- A single end of a rearrangement is not compared with anything.

**"Not found" is not "frequency 0".** A database has only variants, and not the places where its makers could look. gnomAD publishes the number of alleles for every place of its genomes in a file of 12 GB, which this step does not read. If a database has no variants on a contig, or not the type, the state is
`not_judged`. A frequency of 0 is there only if the database has the variant with a count of 0.

A copy-number variant from read depth is not in the long-read collections. So these say `not_judged`, unless they have a similar deletion or duplication.

## The smaller file of gnomAD

The genomes of gnomAD 4.1 are in 24 files with 563 GB together. This step needs only their alleles and a few numbers. A laboratory that wants short-read frequencies for small variants makes the file once, with bcftools:

```bash
for contig in {1..22} X Y; do
    bcftools annotate --remove "^INFO/AC,INFO/AN,INFO/AC_XY,INFO/nhomalt,INFO/non_par" --output-type b --output "chr$contig.bcf" "gnomad.genomes.v4.1.sites.chr$contig.vcf.bgz"
done
bcftools concat --naive --output-type b chr{1..22}.bcf chrX.bcf chrY.bcf | bcftools view --output-type z --output gnomad.genomes.v4.1.sites.small.vcf.gz
```

These commands were tried only on the start of one file. From that, the result should have about 9 GB. The filter of each record has to stay, because it marks the unreliable ones.

## A wrong file stops the Task

A file that is cut off, for a genome with other lengths, in another order than the genome, without any record, or with several alternative alleles in a record stops the Task, and the job log names the file. Otherwise it would look like a database that does not have the variants. The structural files can have any order.

## Resources

It reads each file once and keeps only the structural variants of the sample in memory. 500,000 invented variants and a database with 10 million took 11 seconds and 14 MB on one core. So gnomAD, with 760 million variants, should take a quarter of an hour. No whole database was read yet.

## License

CoLoRSdb has CC BY 4.0, gnomAD CC0 1.0, and ClinVar is in the public domain. The [terms of the 1000 Genomes samples](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/README_1KG_ONT_VIENNA_datareuse_statement.md) say nothing about clinical use, so the reference bundle marks this file as unclear.

## Privacy

The files hold findings, and other users get no access to them. A message can hold a variant, so the messages stay in `compare.log` in the work directory. The job log gets only a reason that names no variant.

## Test a checkout

Run `./dev check gwflow-ont-known-variants` from the repository root. The tests have invented records in the formats of the real files. See the repository's [contributor instructions](../../../AGENTS.md).
