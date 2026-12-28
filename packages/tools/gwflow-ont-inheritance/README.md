# gwflow-ont-inheritance

Compares the variants of a sample with those of its parents, and checks whether the samples of a family fit together. Programs of this package do both, with pysam 0.24.1, edlib 1.3.9, and htslib 1.25. They run no caller.

[gwflow-ont-family-result](../../types/gwflow-ont-family-result) explains every file and every name in them, and what a reader may conclude. This page says how the files are made.

| Task | Retains | Reader |
| --- | --- | --- |
| `family_check(family=, child=, mother=, father=, parameters=CheckParameters(...), resources=, image=)` | `check`: `check.json`, with the Mendelian errors of each chromosome, and `versions` | Only the laboratory |
| `inheritance(family=, child=Person(...), mother=, father=, parents=, check=, joint=, reference=, parameters=ComparisonParameters(...), resources=, image=)` | The files of `FamilyResult` under the names of its fields, and `versions` | The reviewers of the sample |

- `child`, `mother`, and `father` of `family_check` are integrated callsets. `inheritance` also needs the alignment of each person, with the haplotype of each read (the tags `HP` and `PS`).
- `mother` and `father` are the parents who can be compared, each as a `Person(calls, alignment)`. Without any of them, the Task writes `family.json` and `versions.json`.
- **`parents` is a file, because other users can read the command of a job.** It has the consent to secondary findings of each parent who is compared, and why another one is not. Let other users not read it either.

  ```json
  {"mother": {"secondary_findings": false}, "father": {"cause": "closed"}}
  ```

  The causes are `CAUSES` of gwflow-ont-family-result. gwflow notices a change of this file, and then repeats only `inheritance`.
- `joint` has the joint calls of `sniffles2_joint` for the child and each compared parent, in this order.

## How a variant is compared

**First the calls.** Each small variant is written in its shortest and leftmost form. It is the same if a parent has the same form. If not, the Task looks at the variants within 50 bases in both people, and tries which combinations of up to three make the same sequence. It
never combines two variants that are on different copies.

A structural variant is the same if it has the same type, starts at most `max_distance` bases away, or in the same tandem repeat, and has about the same length. A copy-number variant is the same if both overlap for a large part.

**Then the reads**, wherever no parent was called with it, and for each structural variant. **No list of places replaces this step.** A caller that finds nothing in a parent can have ignored three reads with the variant.

- **Small variants.** The bases of a read between 20 bases before and 20 bases after the place are compared with the sequence of the variant and with the reference. The read counts for the closer one, and for neither if both are equally close. In a repeat, it is also compared
  with one unit more and one less. So a read with 10 A does not count as a deletion of one of 12.
- **Structural variants.** A read shows it if it is longer or shorter by about the same length, or if the aligner split it at the same two places in the same direction. This also works for translocations, inversions, and events that are longer than a read. A read is like the
  reference if it goes across the whole place, or across one end with `max_distance` bases on each side. Inside of a tandem repeat, one end is not enough.
- **Copy-number variants** have no reads to count.
- A read counts once. Reads with a mapping quality below `min_mapping_quality`, duplicates, and secondary alignments do not count. The quality of a base does not count either, so one wrong base in a parent makes `maybe_parent`.

**Then the joint call.** It can add reads that show the variant, but it never proves that a parent lacks it. [Sniffles2 writes 0 reads](../gwflow-ont-sniffles2/README.md#call-a-family-together) also where it has not looked.

## How the copy is found

The first of these that says something decides: the karyotype, the genotypes of the parents, for a deletion the variants inside of it, the closest variants in the same phase block, and the haplotype of the reads that show it. The last three need at least two votes, and at
least the share `min_agreement` of them must agree. With only one parent, a variant that this parent lacks votes for the copy of the other one. The margin of a duplication by depth is as long as the duplication itself, but at most 100,000 bases, because the read depth finds the ends only roughly.

## Do the samples fit together?

At each single-base variant for which both people have only one allele, these are the same in a parent and a child. `family_check` divides chr1 to chr22 into parts, and counts the parts in which more than `max_shared_errors` of these variants differ. There, the two people have no
copy in common.

**We count parts and not variants, because errors are spread over the genome, and missing copies are not.** The two chromosomes with the most such parts do not count, so that a chromosome from one parent does not raise an alarm. They become a segment in the result of the child.

We measured the share of such parts in invented families of 22 chromosomes, with genotypes called from invented reads at three depths. `not_checked` stands where nobody can tell:

| Depth | Parent | Brother or sister | Uncle or aunt | Stranger |
| --- | --- | --- | --- | --- |
| 4 | `not_checked` | `not_checked` | `not_checked` | `not_checked` |
| 6 | 0, `fits` | 0.19 to 0.28, `does_not_fit` | 0.47 to 0.64, `does_not_fit` | 0.86 to 1, `does_not_fit` |
| 10 | 0, `fits` | the same | the same | the same |

Two public datasets agree. In a family of the 1000 Genomes ONT project (HG02024 with both parents, one caller, no mask), the share was 0.02 for each parent and 0.58 for strangers, with parts of 500,000 bases. In the GIAB benchmark, the true parents differ at up to 0.05% of the
variants, and the parents of HG002 differ from each other at 26% to 39%.

**The limits are provisional.** Between `fits_up_to` and `does_not_fit_from`, the answer is `not_checked`. A caller that is far too sure of itself at a depth of 6 or less can still raise a false alarm. Nobody has measured this: it needs the reads of a real family (HG002 to
HG004), at several depths, on the cluster. Do that before the first patient.

The laboratory has to say who looks at `check.json`, and what happens then. The pipeline shows it to nobody by itself.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile).

| `CheckParameters` | Meaning |
| --- | --- |
| `min_genotype_quality` | From this genotype quality, a variant counts. |
| `part_length`, `min_informative` | The length of a part, and how many variants it needs to count |
| `max_shared_errors` | Above this share of differences, the two people have no copy in common in a part. |
| `min_parts` | With fewer parts, nobody can tell. |
| `fits_up_to`, `does_not_fit_from` | The share of parts without a common copy, up to which the two fit, and from which they do not |
| `max_equal_share` | From this share of equal genotypes, both samples seem to be of one person. |
| `segment_parts`, `min_segment_share` | A segment has at least this many parts. In half of them, at least this share of the variants differs. |

| `ComparisonParameters` | Meaning |
| --- | --- |
| `max_distance`, `min_similarity` | How far two structural variants can be apart, and how similar their lengths must be, as the shorter one divided by the longer one |
| `min_overlap` | How much of the longer one of two copy-number variants both must share. At least this share of a place must be judged in a parent. |
| `min_mapping_quality` | The lowest mapping quality of a read that counts |
| `long_run` | From this length, a run of one base counts as a repeat in the order of `new_variants.tsv`. |
| `votes_each_side`, `min_agreement` | How many variants on each side vote for the copy, and which share of them must agree |
| `modules` | The modules whose findings are compared, although they are no variants, such as `repeats` |

## Why not another tool?

We looked at these at their source, in December 2026. None needs a GPU, except for speed.

| Tool | License | Why not |
| --- | --- | --- |
| RTG Tools 3.13, `rtg mendelian` | BSD-2-Clause | It checks genotypes and reads no alignment. It cannot tell "not looked at" from "does not have it", and its manual says that variants written in different ways give wrong results. |
| DeepTrio 1.10.0 | BSD-3-Clause | It has models for nanopore reads, but no published accuracy for them. It would call the child again, and give a second answer beside the one that was validated. |
| GLnexus | Apache-2.0 | It merges gVCF files of short reads. The last release is from 2021. |
| Clair3-Nova | BSD-3-Clause | Its models are for older versions of the basecaller. |
| bcftools 1.25, `+mendelian2` | MIT or GPL | It counts genotypes that do not fit, takes them as they are, and looks at no reads. We could not read the documentation of `+trio-dnm2`, which finds new variants in one callset of all three people. |

Sniffles2 (MIT), pysam (MIT), edlib (MIT), and htslib (MIT) may be used for patients.

## Resources

Measured on a workstation with the commands of the Tasks and an invented chr1 of full size, with 400,000 variants in each of the three people:

| Task | Time | Memory |
| --- | --- | --- |
| `family_check` | 5 s | 0.2 GB |
| `inheritance`, one core | 21 s | 1.4 GB |

chr1 is the largest one of 25, with a twelfth of all. So a genome with 5 million variants in each person needs about 5 minutes of one core, and the time for the reads. At a depth of 30, reads of 15,000 bases took 4 seconds for 20 million bases of three people, so about 10 minutes for a genome.
Real files have more in them, and a slower disk. **No whole genome was run.** Each core works on another chromosome, so four cores need up to 6 GB.

## What was tested

- The tests invent a family from its chromosomes, and align invented reads with the real minimap2. So the expected answers come from the inheritance, and not from the program. They have every type of variant, each karyotype that changes the answer, one parent, and no parent.
- The reads of these tests have no errors, and their variants are on a genome of 200,000 bases. **No real family was compared.** How many variants of a real child are `new` or `maybe_parent` is not known.

## Privacy

The files hold findings about three people, and other users get no access to them.

- **The commands have the keys of the family and of the samples, which of the parents are compared, and the parameters.** They have no consent, and do not say why a parent is not compared.
- The messages stay in a file of the work directory. The job log gets only a reason, which is always the same sentence without a person, a place, or a number.
- A withheld result takes as long as any other one, so not even the time of the job tells it.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

## Test a checkout

Run `./dev check gwflow-ont-inheritance` from the repository root. The [example](example/workflow.py) is an invented boy with a variant from each parent, a new one, and one that a few reads of his mother show.
[tests/invented_reads.py](../../../tests/invented_reads.py) wrote it. See the repository's [contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-inheritance/images/runtime/envs/runtime
```
