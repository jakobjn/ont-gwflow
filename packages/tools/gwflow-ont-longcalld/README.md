# gwflow-ont-longcalld

Calls small, structural, and mosaic variants of nanopore reads with longcallD 0.0.12.

`longcalld_call(alignment=AlignedSample(...), reference=Reference(fasta=, fai=), parameters=CallParameters(...), resources=, image=)` retains three callsets, each as a compressed VCF
and its index, and `versions.json`.

| Outputs | Files | Content |
| --- | --- | --- |
| `small_vcf`, `small_tbi` | `small.vcf.gz` | Germline variants whose length changes by less than `min_sv_length` |
| `sv_vcf`, `sv_tbi` | `sv.vcf.gz` | Germline insertions and deletions from that length on |
| `mosaic_vcf`, `mosaic_tbi` | `mosaic.vcf.gz` | Mosaic variants of any length |

- longcallD runs once. Every record goes to exactly one callset. If a site has two alternative alleles, the longer one decides.
- **Mosaic calls have the FILTER value `MOSAIC`.** longcallD itself gives them `PASS` and a genotype such as `0/1`, like a germline variant, and marks them only with `SOMATIC` in INFO. So a
  step that takes the records with `PASS` leaves them out.
- longcallD writes `SVTYPE` and `SVLEN` from `caller_min_sv_length` on. The Task removes them from the small callset. It changes nothing else in the records.
- An alignment without reads or without variants gives three callsets without records.
- The sample name in the VCF is the first part of the alignment's key: `S1` for `S1.A3`. The job fails if the read groups of the alignment name another sample.
- The job fails if the alignment is damaged or cut off. longcallD reports success in that case, and leaves out the variants that it did not see.

## What longcallD does not do

- **It has no option for the ploidy.** Every genotype is diploid, also on chrX and chrY of a male person: a variant on his only copy is `1|1`, and a site where his reads disagree can be `0|1`.
  The Task does not change that. A step that merges callsets must apply the karyotype.
- It calls chromosomes 1 to 22, X, and Y. **It does not call chrM**, or any other contig.
- It finds no inversions, duplications, or translocations.
- **It finds no long deletions.** With invented reads of 10,000 and of 25,000 bases, it called one of 9,000 bases, and none of 12,000 or more. minimap2 probably causes this: with the preset `lr:hq`, it
  splits the alignment of a read at a gap of more than 10,000 bases.
- It calls no mosaic insertion or deletion shorter than `caller_min_sv_length`.
- **It drops variants whose reads all have the same strand.** Of 198 variants in invented reads of one strand, it found 179 at 10x, but only 9 at 40x. With the same reads on both strands, it found 196 at 40x.
- Half of a genotype can be missing, such as `.|1`.

Germline genotypes are phased: `|` in `GT`, and the phase set in `PS`. longcallD can also write the alignment with haplotype tags, a refined alignment, and the names of the reads behind each
variant. The Task leaves these out, because each alignment would be as large as the input, and no later step needs them so far.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline. The [example](example/profile.toml) has the defaults of longcallD.

| Parameter | Option of longcallD |
| --- | --- |
| `min_mapping_quality`, `min_base_quality` | `--min-mapq`, `--min-bq` |
| `min_depth`, `min_alt_reads`, `min_alt_fraction` | `--min-cov`, `--alt-cov`, `--alt-ratio` |
| `caller_min_sv_length` | `--min-sv-len`. It also changes how longcallD compares insertions, and which mosaic variants it calls. |
| `min_mosaic_reads`, `min_mosaic_mei_reads` | `--som-alt`, `--som-mei-alt`. The second one is for inserted mobile elements. |
| `max_mosaic_in_window`, `mosaic_window` | `--max-somvar` |
| `min_sv_length` | None. The Task splits the callsets with it. |

The Task always passes `--ont`, `--autosome-XY`, `--mosaic`, and `--trans-elem`. The last one names the sequences of Alu, L1, and SVA from the release of longcallD, which are in the image.
longcallD's README recommends it for mosaic calls.

## What was tested

- The tests run longcallD on invented reads without errors. They compare every record with the planted variants, including deletions of 49 and 50 bases.
- By hand, on 2 Mb of chr11 of HG002, from the public test data of longcallD: 566 small, 20 structural, and 1 mosaic variant, which are all 587 records. The germline records were the same
  without `--mosaic`, and with 1 and 4 threads.
- **It has not run on a whole genome**, and the accuracy was not measured. The default resources are estimates. longcallD's README says 2 GB for each thread at 40x, and more with mosaic calls.
- No test has an inserted mobile element.

## Privacy

The messages of longcallD count the variants of each chromosome, which can show the sex. They go to `longcalld.log` in the work directory of the job, and not to the job log. Other users can
read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has invented reads of a male person, which
[make_alignment.py](example/make_alignment.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-longcalld` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-longcalld/images/runtime/envs/runtime
```

`AluY_L1_SVA_cons_noPA.fa` is `anno/AluY_L1_SVA_cons_noPA.fa` from the release of longcallD (MIT license, copyright 2024 Dana-Farber Cancer Institute). Take it from the new release when you
change the version, and change the version in its path in [Apptainer.def](images/runtime/Apptainer.def) and in the Task.
