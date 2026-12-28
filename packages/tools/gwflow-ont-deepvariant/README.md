# gwflow-ont-deepvariant

Calls small variants in an alignment of nanopore reads with DeepVariant 1.10.0, on CPUs only.

> **DeepVariant itself has run here on small invented genomes only.** See [what was tested with it](#tested-with-deepvariant-itself). The default tests
> run a [stand-in](#test-a-checkout), because the image has 2 GB.

`deepvariant(alignment=AlignedSample(...), reference=CallingReference.from_index(fasta, fai, par_regions), karyotype=, parameters=DeepVariantParameters(model=, shards=), resources=, image=)`
retains the calls of one sample.

| Output | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `calls.vcf.gz`, `calls.vcf.gz.tbi` | The small variants, and the sites that DeepVariant judged to be reference (`RefCall`) |
| `gvcf`, `gvcf_tbi` | `calls.g.vcf.gz`, `calls.g.vcf.gz.tbi` | The same, and blocks for everything else, as joint calling needs them |
| `versions` | `versions.json` | The versions of DeepVariant and of HTSlib |

- The name of the sample in both files is its key, such as `S1` for the alignment `S1.A3`.
- `model` is DeepVariant's `--model_type`. It must fit the basecall model of the reads, and has no default. The reference bundle pairs the two in `caller_models`.
- The calls are not phased (`--phase_vcf=false`). DeepVariant phases the reads for its own use either way. Its phased output would also write
  two files with fixed names in `/tmp`, where two jobs on one node would meet.

## Shards

Up to `shards` jobs share the genome, and `gather` puts their calls one after the other, in the order of the reference. So the order in which the jobs end does not matter.

- A job calls one contig, or several that are neighbors in the FASTA index. The division makes the longest job as short as possible. It depends only on the index and on `shards`, so
  it is the same for every sample.
- `CallingReference.from_index` reads the index when gwflow plans the workflow, so that file has to exist by then.
- **Only chr1 to chr22, chrX, and chrY are called.** DeepVariant assumes two copies of a contig, and chrM has hundreds in a cell, with variants in some of them. So it needs a
  caller of its own. DeepVariant's own default also leaves out the unplaced contigs and the decoys.
- `gather` fails if a contig has no record in the gVCF file, or if the headers of the shards differ.
- **A contig without reads is one block `0/0` in the gVCF file**, with a `GQ` of 1 and a `MIN_DP` of 0. Reads with mapping quality 0 do not count. A region where all reads map equally well elsewhere can also have `MIN_DP=0`. This alone cannot establish a deletion.
- A job fails if the alignment is damaged or cut off (`samtools quickcheck`). DeepVariant itself fails only if it cannot read what the index
  lists. It succeeded with a cut alignment that was indexed afterwards, without the variants of chrY and with wrong genotypes on chrX.

## One or two copies of chrX and chrY

A job that calls chrX or chrY reads the [karyotype document](../../types/gwflow-ont-samples/README.md#karyotype) of the sample.

| `sex_chromosomes` | Calling |
| --- | --- |
| `XY` | chrX and chrY are haploid (`--haploid_contigs`), apart from the pseudoautosomal regions (`--par_regions_bed`) |
| Everything else, such as `XX`, `X`, `XXY`, and `not_confident` | Every contig is diploid, which is DeepVariant's default |

- The jobs and their commands are the same for every karyotype. DeepVariant prints its own options, and so the choice. Other users can often read a job log, so these
  messages go to `deepvariant.log` in the work directory of the job, which they cannot read.
- In a haploid region, DeepVariant only excludes heterozygous genotypes. It still writes a hemizygous variant as `1/1`.
- **On a single chrX or chrY, `RefCall` and `NoCall` do not show that a variant is absent.** If some of the reads differ, DeepVariant must choose between
  `0/0` and `1/1`. It does not say that it left out another genotype. [The limits](#what-deepvariant-makes-of-a-site-in-a-haploid-region) are below.
- For `X`, `XXY`, and `not_confident`, a genotype on chrX or chrY can be wrong. Read it together with the karyotype.

**The pseudoautosomal regions** must fit the reference. For GRCh38, use [the file that DeepVariant's documentation links to](https://storage.googleapis.com/deepvariant/case-study-testdata/GRCh38_PAR.bed). It is `par_regions` in
[the definition of the human genome](../../pipelines/gwflow-ont-reference/definitions/GRCh38_GIABv3.json). It was compared with other sources:

- NCBI's description of the assembly GRCh38 has the same regions: chrX and chrY 10001–2781479, chrX 155701383–156030895, and chrY 56887903–57217415. The file leaves out the gaps in them, and the base chrX:155701383.
- GIAB's stratification 3.6 has the same regions on chrX.
- In GRCh38-GIABv3, all bases of these regions on chrY are N, and those next to them are not. So the reads of both copies align to chrX, where they are called as diploid.

The Task stops if the file has no region on chrX or on chrY, for example because it names them `X` and `Y`.

### What DeepVariant makes of a site in a haploid region

Measured with DeepVariant 1.10.0, 30 invented reads on each site, and substitutions only. The base qualities were 20 and 40.

| Reads with the variant | Two copies | One copy (`--haploid_contigs`) |
| --- | --- | --- |
| 20% | `0/0` `RefCall` or `./.` `NoCall` | `0/0` `RefCall` |
| 40% to 50% | `0/1` `PASS` | `./.` `NoCall` or `0/0` `RefCall`, with a `GQ` of up to 21 |
| 60% to 73% | `0/1` `PASS` | Either of the above, or `1/1` `PASS` with a `GQ` below 10. One site with 70% was `0/0` `RefCall` with a `GQ` of 45. |
| 77% to 83% | `0/1` or `1/1`, `PASS` | `1/1` `PASS` |
| 87% and more | `1/1` `PASS` | `1/1` `PASS` |

Nearly all reads have a true hemizygous variant, so it is far above these limits. A mosaic variant is not, and an indel in a long homopolymer may not be,
because many nanopore reads have errors there. Indels were not measured.

## Resources

All are estimates. DeepVariant's documentation reports 1 h 43 min for a nanopore genome with 96 virtual CPUs. That is 165 CPU hours, or about
45 minutes for each of 14 jobs with 16 cores. The default of 12 hours leaves room for deeper samples, slower processors, and steps that do not scale. `cores` is also the number of processes (`--num_shards`), so it is part of the command.

## Before clinical use

DeepVariant's README says that it is not a medical device, and not intended for clinical use of any kind. The laboratory must validate it as a part of its own test.

### The model for reads of version 5

**That `ONT_R104` fits reads basecalled with `sup@v5.0.0` or `sup@v5.2.0` is an assumption.** The reference bundle makes it for v5.2.0, which production uses, and the benchmark for both.
A person must decide whether the scores of the benchmark are good enough to accept it.

- DeepVariant 1.10 has one model for reads of R10.4.1. [Its documentation](https://github.com/google/deepvariant/blob/v1.10.0/docs/deepvariant-ont-r104-simplex-case-study.md)
  calls `ONT_R104` "best suited for Oxford Nanopore R10.4.1 chemistry Simplex and Duplex reads".
- The same page says that the model was trained with "Guppy 6+ "SUP" Simplex and Dorado v0.1.1 Duplex", and does not mention
  basecall models of version 5. These came later, [with Dorado 0.7.0](https://github.com/nanoporetech/dorado/blob/master/CHANGELOG.md).
- The public reads of the benchmark have v5.0.0. So its scores say nothing direct about v5.2.0, until the laboratory sequences a GIAB genome itself.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

`./dev image gwflow-ont-deepvariant` builds the image. It has 2.0 GB. The [definition](images/runtime/Apptainer.def) only names the
official CPU image `google/deepvariant:1.10.0` by its digest, and tests what the commands need, except for samtools.

The [example](example/workflow.py) has invented reads of a sample with one chrX and one chrY. [make_files.py](example/make_files.py) wrote them. Set
`WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-deepvariant` from the repository root. It installs this package, and runs the unit tests and the example on local workers.
It does not build DeepVariant's image. Instead, [a small program](tests/stand_in/run_deepvariant) takes the place of `run_deepvariant` in the image of
[gwflow-ont-read-qc](../gwflow-ont-read-qc). It refuses options that DeepVariant 1.10.0 does not have, and writes files of the same form. It is not a variant caller. Its
genotypes follow the limits above, so the tests show what our own code does, and nothing about DeepVariant's calls.

### Tested with DeepVariant itself

Give its image to the script of the example. That took 6 minutes with 2 cores. Repeat it after every change of the command or the version, and first of all on the HPC.

```bash
source .env/bin/activate
python packages/tools/gwflow-ont-deepvariant/tests/integration/run_local.py --image "$(./dev image gwflow-ont-deepvariant)" --workdir NEW_DIRECTORY
```

The example passed, with 3 shards and with 1. The test workflow was also run with other alignments. The genome was invented, with 13,600 bases.

| Alignment | Result |
| --- | --- |
| The example, as a sample with two copies of chrX | The genotypes that the tests expect of the stand-in |
| No reads at all, and a shard without reads beside one with reads | Success. Every contig is in the gVCF file. |
| Cut within a block, or between two blocks, with the complete index, and a block with changed bytes | DeepVariant fails with `DATA_LOSS`, and so does the job |
| Only the end marker missing, or cut and indexed afterwards | DeepVariant succeeds. The Task now checks for it, and fails. |

- The sample in the files has the name of its key, although the read group of the alignment names another one.
- DeepVariant's messages show its options, its environment, and how many candidate variants a shard has. They show no position, genotype, or read, also not after a failure.

**Still untested:** real reads, a human genome, indels, the time and memory of a full-size shard, and the quality of the calls.

See the repository's [contributor instructions](../../../AGENTS.md).

## Change the runtime

For another version of DeepVariant, change the digest and the version in [Apptainer.def](images/runtime/Apptainer.def), and compare the options and
models in this package and in the stand-in with the documentation of that version.
