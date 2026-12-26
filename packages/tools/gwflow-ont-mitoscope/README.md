# gwflow-ont-mitoscope

Finds small variants and large deletions of the mitochondrial genome with the steps of [MitoScope](https://github.com/czakarian/mitoscope) 0.6.3 and its variant caller
[Baldur](https://github.com/heathsc/baldur) 1.3.0.

`mitoscope(sample=, reference=MitoscopeReference(...), parameters=MitoscopeParameters(...), resources=, image=)` retains

| Output | File | Content |
| --- | --- | --- |
| `result` | `result.json` | The [module result](../../types/gwflow-ont-module-result) |
| `vcf`, `tbi` | `calls.vcf.gz`, `calls.vcf.gz.tbi` | All that Baldur wrote, on `chrM`, with one allele in each record. `HPL` is the share of the molecules. |
| `versions` | `versions.json` | The versions of the tools |

- `sample` is the sorted alignment to the whole genome. Its reads on `chrM` are aligned again.
- `MitoscopeReference(fasta, fai, mitochondrial_fasta, kmers_pre, kmers_suf)`: the genome, and `MT.fasta`, `MT.k29.kmc_pre`, and `MT.k29.kmc_suf` from the directory `resources` of MitoScope.
- `mitoscope_loci()` gives the loci without running anything.

| Locus | What it is |
| --- | --- |
| `small_variants` | Findings of the kind `mitochondrial_variant` with `position`, `ref`, `alt`, `share`, and `reads` |
| `large_deletions` | Findings of the kind `mitochondrial_deletion` with `length`, `share`, and `reads` |
| `origin` | Always not assessed, see [below](#the-ends-of-the-circular-genome) |

**The module has the last word about small and structural variants of `chrM`.** No other caller of this pipeline looks for them there. Should a callset have such a variant anyway, the [integration](../gwflow-ont-integration)
gives it the tier `check`, unless this module found it too. Each finding is a variant too, with its `share`, and the integration adds it to the callset.

## The reference

`chrM` of GRCh38 is the revised Cambridge Reference Sequence (rCRS, NC_012920.1, 16,569 bases), and so is `MT.fasta` of MitoScope. **Positions are therefore those of the rCRS**, which reports and databases use. The job
compares the two sequences and stops if they differ. The older sequence in the hg19 of UCSC has 16,571 bases.

## The steps

1. KMC keeps the reads that share at least `min_kmers` k-mers with the mitochondrial genome. So a read under about 2,500 bases never counts.
2. minimap2 aligns them to the mitochondrial genome alone.
3. MitoScope's script `filter_bam.py` leaves out **copies in the nucleus** (NUMTs): reads in which many bases do not align, because they continue in nuclear sequence, and reads in which most CpG sites are
   methylated, because mitochondrial DNA is not. It also leaves out reads that lie on both strands.
4. Baldur estimates the share of each base and of each deletion.

A finding has the filter `PASS` for its allele and is in at least `min_reported_share` of the molecules. `variants_below_the_reported_share` counts the others with `PASS`, and they are in the callset.

## When it is not assessed

- No read is on `chrM`, or the steps above keep none.
- A judged position has fewer than `min_depth` reads. Baldur itself writes no allele with fewer than 3 reads, or on only one strand, so it can see nothing there. A blood sample has hundreds or thousands of reads at each position.

**The tools do not say this themselves.** With one read, and with none, Baldur 1.3.0 ends without an error and writes a callset without variants. Two more traps are closed in the job:

- KMC 3.2.1 and 3.2.4 keep no read at all, also without an error, if the name line of a read has a tab. The methylation tags are there, so the job replaces the tabs for this step, as MitoScope does.
- KMC ends with an error if there is no read, which is not an error of the sample.

## The lowest share

How small a share can be seen depends on the depth. `lowest_visible_share` is 3 divided by the lowest depth: below it, no variant can be written at that position. No limit is validated, so it only informs. In a
[study of older Nanopore chemistry (R9) with enriched DNA](https://doi.org/10.1038/s41598-024-78270-0), reads showed shares from about 12% at a depth of 152, and about 5% at 700 to 810.

## The ends of the circular genome

The reference is a line, and the genome is a circle. A read over position 1 becomes two alignments, and both count. So variants near the ends are found, but

- minimap2 cuts off a change in the last bases of the reference. The first and the last 9 bases are not judged.
- **Baldur does not see a deletion over position 1.** In a test with such a deletion in half of the molecules, it wrote nothing. The reason is that it gets the parts of a read one by one.

Both are the locus `origin`, which is not assessed in any sample. Most known large deletions leave this region alone, because the molecule needs it to be copied.

## What was tested

- The tests run the real tools on invented reads of the public reference sequence: changes in all, some, and few molecules, a deletion of 4,977 bases, copies in the nucleus with and without methylation, both ends of the
  genome, too few reads, and another reference.
- With MitoScope's own public test file (134 reads of HG002 from PacBio), the Task found 12 changes with a share of about 100% and one of 6%.
- **It has not run on Nanopore reads of a real person**, and no value is validated. A sample with a known heteroplasmy is what is missing.

## License

MitoScope is under the MIT license, and Baldur under BSD-3-Clause. Both allow clinical use. KMC and the Bioconda build of BCFtools are under GPL-3.0, and minimap2 and SAMtools under MIT.

- MitoScope was last released on 2026-12-15. It is a Nextflow workflow, so only its script `filter_bam.py` is in the image, and the other steps are repeated here.
- Baldur has no Conda package. The image compiles it from the commit of version 1.3.0 of 2025-10-21, with the versions of its `Cargo.lock`.
- MitoScope also names the haplogroup, assembles the genome, and annotates the variants. None of that is here. The haplogroup says something about the ancestry of a family, and annotation is a step of its own.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

Set `WORKFLOW_SIF` to the absolute path of your image when using a development build of the [example](example/workflow.py). The example also needs the k-mers. Run this in its directory, inside the image:

```bash
kmc -k29 -ci1 -fm MT.fasta MT .
```

## Test a checkout

Run `./dev check gwflow-ont-mitoscope` from the repository root. It installs this package and builds its image,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml) for the tools, or [the other one](images/runtime/compiler/environment.yml) for the compiler, and write the lock from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-mitoscope/images/runtime/envs/runtime
```

Baldur is linked to HTSlib of the build environment, and uses that of the runtime environment. Keep both at the same version.
