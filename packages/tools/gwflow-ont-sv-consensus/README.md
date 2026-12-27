# gwflow-ont-sv-consensus

Combines the structural variants that Sniffles2, cuteSV, SVPG, and longcallD called in one sample. Truvari 5.5.0 finds the calls of the same event, and kanpig 2.0.2 genotypes one
call of each event.

`sv_consensus(callsets=SvCallsets(sniffles2=, cutesv=, svpg=, longcalld=), alignment=AlignedSample(...), reference=Reference(fasta=, fai=, par_regions=), karyotype=, parameters=ConsensusParameters(...), resources=, image=)`
retains

| Outputs | File | Content |
| --- | --- | --- |
| `vcf`, `tbi` | `consensus.vcf.gz` | One record for each event that at least one caller supports |
| `raw_calls` | `raw_calls.tsv` | One row for each alternative allele of each callset: its place, its type, its filter and genotype, the consensus record that it belongs to, and its status |
| `versions` | `versions.json` | The versions of Truvari, kanpig, and htslib |

Any of the callsets can have no records, and all of them. The same files always give the same results.

## Who supports a call

| Field | Content |
| --- | --- |
| `SNIFFLES2`, `CUTESV`, `SVPG`, `LONGCALLD` | The calls of this caller that support the record, by their ID in its own callset. The field is missing if there is none. longcallD gives no IDs, so its calls are named `CONTIG_POSITION_TYPE_LENGTH`, with the position in its callset. |
| `ERROR_MODES` | The independent kinds of evidence. **Use this field to judge a call, and do not count the callers.** Sniffles2, cuteSV, and SVPG look for the same signs in the same alignment, so they make the same mistakes. Together they are `read_signatures`. longcallD aligns the reads again and phases them. It is `phased_consensus`. |
| `CANNOT_CALL` | The callers that cannot report this type of variant, so their silence says nothing |
| `REJECTED` | Similar calls that their own caller filtered, or that have the genotype of the reference there. They are no support. |
| `CALLED_AS` | The types that the supporting calls have in their own callsets, such as `DUP,INS` |
| `DUPLICATED` | For an insertion that is a second copy of the bases beside it: the first and the last of these bases, such as `1001,7000`. [It is a duplication of them.](#an-insertion-that-is-a-duplication) |
| `KANPIG` | `alternate`, `reference`, `no_answer`, or `not_tried` |

**kanpig decides nothing.** A call that it finds no reads for, or that it gives the genotype of the reference, stays in the consensus, and `KANPIG` says so. The genotype, its quality, and the reads are in the sample column.
kanpig gives an answer only for a deletion or an insertion with a sequence, up to `max_genotyped_length`. All others are `not_tried`, with the genotype `./.`. The genotypes of the callers are in `raw_calls.tsv`.
The order of the alleles in a genotype such as `0|1` holds only among near calls with the same `PS`.

### Which caller finds what

This is what each caller found of the variants that we planted in invented reads.

| Event | Sniffles2 2.8.1 | cuteSV 2.1.4 | SVPG 1.5.0 | longcallD 0.0.12 | Behind it at most |
| --- | --- | --- | --- | --- | --- |
| Deletion up to about 10 kb, insertion | yes | yes | yes | yes | Four callers, both kinds of evidence |
| Deletion from about 10 kb to 100 kb | yes | yes | yes | no | Three callers, one kind of evidence |
| Inversion up to 100 kb | yes | yes | no | no | Two callers, one kind of evidence |
| Tandem duplication up to 100 kb | yes | rejects it | a short one, as an insertion at another place | no | **Sniffles2 alone** |
| Deletion, inversion, or duplication above 100 kb | yes | no | no | no | **Sniffles2 alone** |
| Translocation that turns a piece around | yes | yes | no | no | Two callers, one kind of evidence |
| Translocation that keeps the direction of both pieces | no | yes | no | no | **cuteSV alone** |

- **Only a deletion up to about 10 kb or an insertion can have both kinds of evidence.** For every other event, one value in `ERROR_MODES` is the most there can be, and says nothing against it.
- The insertions had 200 and 400 bases. Longer ones were not tested. A read must span them.
- The 100 kb are the largest length that the science profile gives to cuteSV and SVPG. It does not hold for breakends.
- cuteSV gave the duplications, each on one of two copies, the genotype of the reference. They are in `REJECTED`.
- `CANNOT_CALL` knows the types, but not the lengths. It does not name longcallD for a deletion of 30 kb, or cuteSV and SVPG for one of 120 kb.
- Sniffles2 misses the last kind because of a [fault of this version](../gwflow-ont-sniffles2/README.md#why-version-281).

### Above 100 kb, look at the read depth

**It is no independent evidence that Sniffles2, cuteSV, and SVPG agree.** All three look at how the same reads are split. In an invented person, we inserted a copy of 6 kb from 1 Mb
further on in the same chromosome. Nothing was deleted.

| Limit on the length for cuteSV and SVPG | False deletion of 1 Mb | False duplication of 1 Mb |
| --- | --- | --- |
| 100 kb, as in the science profile | Sniffles2 | Sniffles2 |
| None | Sniffles2, cuteSV, and SVPG | Sniffles2. cuteSV gave it the genotype of the reference. |

- A real deletion or duplication of this size changes the read depth. So compare it with the [copy-number variants](../../composites/gwflow-ont-cnv-evidence), which come from the read depth alone.
- The read depth does not show an inversion or a translocation.
- A higher limit adds callers, but no evidence.

## What is one event

| Calls | Compared by |
| --- | --- |
| Deletions, and insertions | Distance, length, and sequence. The sequence of an insertion can be shifted, as in a tandem repeat, and in lower case. Without a sequence, as with `<INS>`, only distance and length count. The same holds for a deletion of more than 25 kb that is written as `<DEL>`. |
| A duplication and an insertion | The bases of the duplication are compared with the insertion. If they agree, the record is the insertion, because kanpig can genotype it. [`DUPLICATED`](#an-insertion-that-is-a-duplication) says that it is a duplication. |
| Inversions, and their breakends | An inversion and the up to four breakends that Sniffles2 writes for it are one event. |
| Breakends | The places of both sides, and their directions. Each is first described from the side that comes first in the reference. So the two sides of one junction are one event, and the two junctions of a balanced translocation are two. |

### An insertion that is a duplication

Callers write one event in two ways: `<DUP>` with both ends, or an insertion of the second copy. The two do not mean the same for a gene. So an insertion of the consensus has `DUPLICATED` if one of these is true, in this order:

1. Its bases are a second copy of the bases around its place, and `min_sequence_similarity` of them agree. The insertion can be at any place of the original, because all these places give the same sequence.
2. One of the calls that support it is a duplication. `DUPLICATED` has the place of that call.

The record stays `SVTYPE=INS` with its bases and its place. The benchmark and kanpig need it like that, and the truth of the benchmark has such an event as an insertion. The annotation, the ranking, the page, and the report
treat it as a duplication of these bases, and so do the tiers, the integration, and the comparison with the parents.

It stays an insertion of unknown origin, without a word about it, if

- the copy is somewhere else in the genome and not beside its original, or is turned around,
- fewer bases agree, or
- the insertion comes from DeepVariant or from the small variants of longcallD alone. They are not in this callset.

These stay apart:

- Two calls of the same caller, except those of an inversion and of breakends. They can be the two alleles of a repeat.
- An insertion that a caller puts more than `max_distance` away. SVPG calls the duplication of the test data 610 bases after its start. It is a record of its own, next to the duplication.
- Two calls whose lengths differ too much. With 0.95, that is 3 bases for a variant of 50.
- A deletion or a duplication, and breakends for the same event.

The record is described by one supporting call that is long enough: one with a sequence if there is any, then an inversion rather than its breakends, and then the first of longcallD, Sniffles2, cuteSV, and SVPG.

**No raw call is lost.** The status in `raw_calls.tsv` is one of these.

| Status | Meaning |
| --- | --- |
| `supports` | It supports the record in the column `consensus`. |
| `rejected_by_caller` | Its caller filtered it, or gave it the genotype of the reference. Without the support of another call, it has no consensus record. |
| `too_short` | It is shorter than `min_sv_length`, and so are all calls like it. **Such an allele can be in no small callset either:** longcallD can have a long and a short allele in one record, and that record is only among its structural variants. |

A call shorter than `min_sv_length` counts as support for a longer one that it is similar to.

## Copies of chrX and chrY

The job reads `sex_chromosomes` from the karyotype document. If it is `XY`, the option `--ploidy-bed` tells kanpig to expect one copy of chrX and chrY outside the regions in `par_regions`, and the genotype is `1` or `0`.
With any other karyotype, all genotypes are diploid. The plan of the Tasks is the same for every karyotype.

## Parameters

They have no defaults, because they belong to the science profile of a pipeline.

| Parameter | Option |
| --- | --- |
| `min_sv_length` | The shortest call that can make a consensus record, and `--sizemin` of kanpig |
| `max_distance`, `min_sequence_similarity`, `min_size_similarity`, `max_breakend_distance` | `--refdist`, `--pctseq`, `--pctsize`, and `--bnddist` of `truvari collapse` |
| `max_genotyped_length`, `min_genotype_mapping_quality` | `--sizemax` and `--mapq` of `kanpig gt` |

kanpig has no minimum number of reads. It uses only reads that span all the near calls and 1000 bases on each side, so it often has no answer for a long deletion.

## What was tested

- The tests run Truvari and kanpig on callsets with invented calls, and compare the groups with the expected ones.
- The callsets of the [example](example) are what the four callers wrote for invented reads. All 32 calls belong to the ten expected records.
- By hand, once: deletions, tandem duplications, and inversions of 30 kb and 120 kb, with reads of 10 kb, through all four callers and the consensus.
- By hand, once: copies of 2 kb and 6 kb from 1 Mb away, and a deletion of 2 Mb, through all of them but longcallD.
- **It has not run on a whole genome**, and the accuracy was not measured. The default resources are estimates.
- kanpig accepts an alignment without its end marker, so the job looks for the marker itself.

## Privacy

The messages of Truvari and kanpig have positions and genotype counts. They go to `consensus.log` in the work directory of the job, and not to the job log. Other users can read neither that file nor the outputs.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has the invented reads of a male person, which
[tests/synthetic_svs.py](../../../tests/synthetic_svs.py) wrote. Set `WORKFLOW_SIF` to the absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-sv-consensus` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-sv-consensus/images/runtime/envs/runtime
```
