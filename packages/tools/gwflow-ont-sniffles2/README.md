# gwflow-ont-sniffles2

Calls structural variants of nanopore reads with Sniffles2 2.8.1.

`sniffles2_call(alignment=AlignedSample(...), reference=Reference(fasta=, fai=, tandem_repeats=), parameters=CallParameters(...), resources=, image=)` retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `sv.vcf.gz` | The calls of Sniffles2 as it wrote them, without the date in the header |
| `snf` | `sv.snf` | Sniffles2's own file with all candidates, for `sniffles2_joint` |
| `versions` | `versions.json` | The version of Sniffles2 |

- `tandem_repeats` is a BED file, not compressed, with the tandem repeats of the reference. Sniffles2 then groups the reads inside a repeat in another way. The bundle for GRCh38 has the one
  that Sniffles2 distributes, as `tandem_repeats_bed`. The job fails if it has none of the chromosomes.
- An alignment without reads or without variants gives a callset without records.
- The sample name in the VCF is the first part of the alignment's key: `S1` for `S1.A3`.
- The job fails if the alignment is damaged. Sniffles2 itself reports success if it cannot read one chromosome, and leaves out its variants.
- The same alignment always gives the same VCF file.

## Call a family together

`sniffles2_joint(candidates={"S1": ..., "S2": ..., "S3": ...}, reference=, resources=JointResources(...), image=)` takes the `snf` of each person by the name of the sample, and retains `joint.vcf.gz` with its
index and `versions.json`. The VCF has one column for each person, in the order of `candidates`. It has a variant if the filters of Sniffles2 accept it in at least one of them. **So it also has the
variants that only one parent has.** Do not give it to a reader of the child's results.

Read the numbers of a person with care:

- **"0 reads" does not mean that no read has the variant.** Sniffles2 writes that if the person has no candidate there. With one read that has the variant, there is no candidate. We saw candidates from two
  reads on. For some of our invented parents with two or three such reads, the joint call still said "0 reads".
- The Task sets `--combine-support-threshold 1`. With the default of 3, a parent whose candidate has two reads looks like a parent without the variant.
- `./.` with 0 reads means that Sniffles2 has no depth for this person at this place. It has none in a stretch of 100 kb without any candidate, even if there are many reads.
- **It leaves out every breakend (`BND`).** Version 2.8.1 calls them in one person, but wrote none for three people who share a translocation and an inversion. So a joint call never answers whether a
  translocation is inherited.

The job fails if Sniffles2 cannot read a file of candidates. Sniffles2 itself reports success then, and leaves out the variants of a chromosome.

## What Sniffles2 does not do

- **Its genotypes are always diploid**, also on chrX and chrY of a male person. The Task does not change them. The option `--genotype-ploidy` accepts only 2.
- **It misses every translocation that keeps the direction of both pieces.** This is a known fault of 2.8.0 and 2.8.1:
  [issue 612](https://github.com/fritzsedlazeck/Sniffles/issues/612). These versions report a breakend only if a read continues on the other strand. cuteSV reports both kinds.
- In a breakend such as `[chr2:7002[A`, the position of the other side is one base too high: [issue 617](https://github.com/fritzsedlazeck/Sniffles/issues/617).
- **A copied piece can look like a large deletion and a large duplication.** In an invented person, we inserted a copy of 6 kb from 1 Mb further on in the same chromosome. Nothing was
  deleted. Sniffles2 reported a deletion of 1 Mb and a duplication of 1 Mb there, both with the filter `PASS`, because the reads jump to the copied piece and back. It reported a copy of 2 kb
  correctly, as an insertion. cuteSV and SVPG make the same mistake, so [check such a call by the read depth](../gwflow-ont-sv-consensus/README.md#above-100-kb-look-at-the-read-depth).
- It describes an inversion as one `INV` record and also as up to four `BND` records.
- The Task calls chr1 to chr22, chrX, and chrY, like longcallD. It names them, because Sniffles2 skips a contig shorter than 1 Mb that is not named.

## Why version 2.8.1

**Do not go back to 2.7.5**, the last version before these faults. It reports both kinds of translocation, but describes many of them wrongly. We ran both versions on the same invented reads:

| Planted | 2.8.1 | 2.7.5 |
| --- | --- | --- |
| Translocation that keeps the direction | Nothing | At best, one side of each junction is right, within one base. The other side has the wrong direction, and often a place about half a read length away. |
| Translocation that turns a piece around | All four sides, two of them one base off | Each side has the wrong direction, or a place about 2,500 bases away |
| Tandem duplication on one of two copies | 10 reads, genotype quality 60 | 7 reads, genotype quality 8 |
| Deletions of 46, 48, and 49 bases, with `--minsvlen 50` | Left out | Reported |

The other deletions, the insertions, and the `INV` record were the same. 2.7.5 writes no breakends for an inversion. It takes the direction from the order of the pieces in the read, and ignores the strand of the read. With it, the consensus of the
test data would have two translocations that do not exist.

Move to a newer version when a release has the fix of issue 612, and the test `test_translocations` shows both kinds. The test names what else to change.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Option of Sniffles2 |
| --- | --- |
| `min_support` | `--minsupport`. With `auto`, it is 1.5 reads and a tenth of the depth, rounded. Three quarters of that depth come from the region of the variant, and the rest from the whole chromosome. The default of 2.8.1 is 3 reads, although its help says `auto`. |
| `min_mapping_quality` | `--mapq` |
| `min_sv_length` | `--minsvlen`. Sniffles2 writes no variant that is shorter. Its default `~50` would keep somewhat shorter ones that have good support. |

## What was tested

- The tests run Sniffles2 on invented reads with 1% errors. They compare every record with the planted variants: deletions, insertions, a tandem duplication, an inversion, and both kinds of translocation.
- They call an invented child and two invented parents together, and compare the genotypes with the planted variants. They also show the limits of the section above.
- **It has not run on a whole genome**, and the accuracy was not measured. The default resources are estimates.

## Privacy

The messages of Sniffles2 count the variants. They go to `sniffles2.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has the invented reads of a male person, which
[tests/synthetic_svs.py](../../../tests/synthetic_svs.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-sniffles2` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-sniffles2/images/runtime/envs/runtime
```
