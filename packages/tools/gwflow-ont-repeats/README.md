# gwflow-ont-repeats

Measures short tandem repeats that can cause a disease with [LongTR](https://github.com/gymrek-lab/LongTR) 1.2 and [STRdust](https://github.com/wdecoster/STRdust) 1.7.1, and compares them with the ranges of
[STRchive](https://strchive.org).

`repeats(alignment=, karyotype=, reference=, catalogue=, parameters=RepeatParameters(...), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result), with one locus for each chosen entry of the catalogue |
| `alleles` | `alleles.tsv` | Each allele that a tool found, also those of a locus without a finding: its length in bases and in units, and the ranges that it is in |
| `longtr`, `strdust` | `longtr.vcf.gz`, `strdust.vcf` | The callsets of the two tools |
| `versions` | `versions.json` | The versions of both tools |

- `alignment` is the alignment with haplotypes, as [gwflow-ont-longphase](../gwflow-ont-longphase) writes it. A read without a haplotype is normal. `karyotype` is the document of [gwflow-ont-karyotype](../gwflow-ont-karyotype).
- `catalogue` is `STRchive-loci.json` with the name of its release, because the file does not name it. Each title and each finding has this name. The file must exist when the workflow is defined.
- **`loci` in the parameters is the choice of the laboratory, and has no default.** Only these entries are looked at. So no file has a result that nobody asked for, such as the one for Huntington disease.
  `repeat_loci(catalogue, names)` gives the loci without running anything.

## What the result says

A repeat is *no finding* only if both tools found each copy, every length is in the benign range, and nothing speaks for a copy that they did not see. Everything else is a finding, or *not assessed* with all reasons.

| Kind of finding | Meaning |
| --- | --- |
| `repeat_length` | A length outside the benign range. The summary has the lengths of both tools. |
| `longer_than_reads` | Reads end inside the repeat, so a copy is longer than they are. `longer_than` has the most bases that a read holds of it. |
| `pathogenic_motif` | The repeat has the motif of the disease, where the reference has another one, as in *RFC1*. Without that motif, a length below the pathogenic range is no finding there. |

- **The ranges are data of the catalogue.** They have gaps, and some overlap. The summary says "in none of the ranges" or names both. A copy that is shorter than the benign range is a finding too.
- **Three entries of v2.31.0 give everybody a finding**, so think before you choose them: `MSA_BIN1` and `XDP_TAF1` have no benign range, and in `FAME8_RAI1` the reference itself has a length in the pathogenic range. `MODY8_CEL` and
  `ADTKD_MUC1` have no range at all, and are never assessed.
- **If the two tools disagree, the summary says so**, and has the lengths of both. They disagree if their lengths are in different ranges, or if one of them did not find each copy. Nobody chooses one of them.
- The number of units is a whole number: the bases of the allele without the part of a unit that the region has in the reference.
- `reads_across_…` has the number of reads that cross each repeat. Nothing is judged by a depth, except by the smallest number of reads for which STRdust reports a copy (`min_reads`).

**The module has the last word about small and structural variants in the chosen repeats**, because the other callers cannot measure a length there. The [integration](../gwflow-ont-integration) gives their calls in these places the tier
`check`. A finding is no variant in a VCF file, because it is a length and not a sequence, so it is only in the list of findings.

## When a repeat is not assessed

| Reason | What the tools do then |
| --- | --- |
| A tool has no result, or not for each copy | LongTR leaves the repeat out of its callset, and only its log says so. STRdust writes `.`. |
| Fewer than `min_reads` reads of a haplotype cross it | **STRdust puts the reads of both haplotypes together, and can report two equal copies.** LongTR does the same with every sample. |
| Reads end inside it, and nobody knows whether each copy was seen | STRdust says so only from a few reads on. **LongTR leaves such reads out, and can report two equal copies.** |
| The chromosome does not have one or two copies, or the number is not clear | Both assume two, or one if they are told |
| STRdust could not tell the copies apart, or the reads of a copy differ much | It writes a flag |

If something else about the repeat is a finding, these reasons are in its text instead.

chrX and chrY count as one copy only if the sex chromosomes are exactly `XY`. Then both tools report one allele, and nothing else is expected.

A copy that only some of the cells have longer is not looked for.

## How the tools run

- Haplotypes count only together with their phase set. STRdust does this: where two phase sets meet, it takes the one with more reads. **LongTR reads the haplotype without the phase set, so it does not get the option `--phased-bam`**, and
  finds the alleles from the lengths alone.
- STRdust runs with `--alignment-all`, so it measures repeats that look like the reference too. It never runs with `--pathogenic`, because this loads a catalogue from the internet.
- LongTR has a limit for the length in the reference (1000 bases), and leaves out longer ones. The Task raises it to the longest chosen repeat.
- If a tool fails, for example on a damaged alignment, the Task fails. Its messages are in `repeats.log` in the work directory of the job, because they can hold findings.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile).

| Parameter | Goes to |
| --- | --- |
| `min_reads` | `--support` of STRdust and `--min-reads` of LongTR. The default of LongTR (10 reads of both copies) would leave out samples of a low depth. |
| `min_mapping_quality` | `--mapq` and `--min-mapq` |
| `min_base_quality` | `--min-mean-qual` of LongTR. **Its default of 30 leaves out most nanopore reads, and then the callset is empty without an error.** |

## Licenses

LongTR has the GPL 2.0, STRdust the MIT license. The repository of STRchive has the MIT license, and its website says "Research use only". Ask before you use the ranges for a diagnosis.

## What was tested

- The tests run both real tools on invented reads: normal and longer repeats, copies longer than the reads, few reads of a copy, no reads, one and three copies, two phase sets that meet at the repeat, reads of two joined molecules, another
  motif, and a damaged alignment.
- By hand, the Task's program ran on all 83 loci of STRchive v2.31.0, each on an invented chromosome of its own. With two usual copies, only the three entries above had a finding. With one pathogenic copy, all loci with a
  pathogenic range had one, except for *PLIN4*. Its repeat of 3000 bases was too long for the invented reads of 5000 bases, and it was not assessed.
- **It has not run on real reads**, and no value is validated. Real reads have more errors in repeats than invented ones. A sample with a known repeat length is what is missing. The default resources are estimates.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py). All files of the example are invented, and
[synthetic_repeats.py](../../../tests/synthetic_repeats.py) writes them.

## Test a checkout

Run `./dev check gwflow-ont-repeats` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

The packages of LongTR and STRdust need different versions of HTSlib, so each has its own environment. Edit its `environment.yml`, and write its lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-repeats/images/runtime/envs/longtr
./dev lock packages/tools/gwflow-ont-repeats/images/runtime/envs/runtime
```
