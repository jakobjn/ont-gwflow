# gwflow-ont-locityper

Finds the haplotypes of a pangenome that fit hard loci of a sample best, such as the genes of HLA, with [Locityper](https://locityper.vercel.app) 1.8.2. Two more Tasks prepare what this needs.

| Task | Runs | Retains |
| --- | --- | --- |
| `kmer_counts` | Once for each genome | `counts` (`counts.jf`), the 25-mers that the genome has more than once |
| `locus_database` | Once for each pangenome and list of loci | `database` (`database.tar`), the haplotypes of every sample at each locus |
| `locus_genotypes` | Once for each sample | `result` (`result.json`), the [module result](../../types/gwflow-ont-module-result), and `genotypes` (`genotypes.json`), what Locityper wrote for each locus |

All of them also retain `versions` (`versions.json`).

## The genotypes of a sample

`locus_genotypes(sample=, karyotype=, panel=Panel(fasta, fai, counts, database), loci=panel_loci(bed), parameters=GenotypeParameters(background_region), resources=, image=)`

- `sample` is the sorted alignment to the whole genome. Locityper takes the reads at each locus, those without a place, and those on short contigs. It ignores the haplotypes of the reads.
- `karyotype` is the document of [gwflow-ont-karyotype](../gwflow-ont-karyotype).
- `panel_loci(bed)` reads the BED file of the panel while the workflow is planned, because every sample has a result for every locus.
- `background_region` is where Locityper learns the depth and the errors of the reads. Its own choice for GRCh38 is chr17:72062001-76562000.

Every locus that was judged has one finding of the kind `panel_haplotypes`.

| Detail | Meaning |
| --- | --- |
| `haplotypes` | The haplotypes of the panel for the two copies, such as `HG00097.1`. `GRCh38` is that of the genome. |
| `probability`, `quality` | How sure Locityper is that no other pair of its panel fits better, and the same as a Phred score. Both are low if the panel has nearly equal haplotypes. |
| `reads`, `reads_that_fit_other_haplotypes_better` | The reads that it used, and those that fit another haplotype but none of these two. Many of them point to a haplotype that the panel lacks. |

**This is no variant callset and no diagnosis.** The named haplotype can differ from that of the patient, and Locityper always names one, however different it is. Its authors give
[no limit for a reliable result](https://locityper.vercel.app/genotype). They compare a value with those of other samples at the same locus. So the document has the values, and nothing here judges them.

**The benchmark samples look too good.** The graph of the HPRC has the haplotypes of many public genomes, such as HG002. Use a database without the sample, which the
[reference pipeline](../../pipelines/gwflow-ont-reference/README.md) builds as `loo_locityper_db`.

### When a locus is not assessed

| Reason | Whose rule |
| --- | --- |
| No read fits the locus, there are fewer than 5 reads, or no pair of haplotypes stands out | Locityper's warnings `NoReads`, `FewReads`, and `NoProbableGenotype`. **It names two haplotypes in spite of the last two.** |
| The locus is shorter than half the mean length of the reads, and 400 bases | Locityper stops at such a locus with an error. A locus of 3,000 bases can thus work for one sample, and not for the next. Choose loci of at least 10,000 bases. |
| The sample does not have two copies of the chromosome, or their number is not clear | Locityper can work with another number of copies, but its authors have not tested that. |

**Locityper ends without an error if it fails at a locus.** With any other reason than these, such as too little memory, the job fails and names the loci. It also fails if there is no read in the background region.
The haplotypes of these loci can identify a person. So other users can read neither the results nor the messages of Locityper, which stay in `locityper.log` in the work directory.

## The inputs

- `loci` is a BED file with the columns contig, start, end, and name.
- `Pangenome` holds the variants of the pangenome, the genome, its index (`.fai`), and the counts. The VCF must be on GRCh38, be compressed
  with bgzip, and have phased genotypes. Overlapping variants must be gone, as after `vcfbub -l 0`. The files `.vcf.gz` of the HPRC
  Minigraph-Cactus graphs have been through `vcfbub` already.

## The database

- **Names.** Haplotypes are called after the sample and the haplotype number, such as `HG00097.1`, and that of the genome `GRCh38`.
- **Equal haplotypes** are stored once. `discarded_haplotypes.txt` of the locus lists the others.
- **Larger loci.** Locityper moves the ends of a locus outward, by at most 200 kb, if a variant crosses them. `ref.bed` has the final region.
- **Failed loci.** Locityper 1.8.2 ends without an error when it cannot add a locus, for example because no variant is on its contig or
  because variants overlap. `locus_database` then fails, and names the loci.
- **Missing variation.** The authors recommend haplotypes from assemblies, and call the VCF a
  [shortcut](https://locityper.vercel.app/target). Variation that the VCF lacks makes a haplotype look more like GRCh38 than it is.

- **No comparison of the haplotypes.** Locityper has a command `align` for that, which this package does not run. Without it, the results lack the distance between similar pairs of haplotypes.

The tests run the real tools on a synthetic genome of 101,500 bases with three samples, and compare every haplotype with the sequence it was made
from. They also genotype invented people with these haplotypes, and find each one. A human genome has not been tried, so the default resources are guesses.

## License

Locityper is under the MIT license, which allows clinical use. Version 1.8.2 is on Bioconda, and its [repository](https://github.com/tprodanov/locityper) is active. The method is published:
[doi:10.1038/s41588-025-02362-4](https://doi.org/10.1038/s41588-025-02362-4). The haplotypes have the terms of the pangenome that you choose.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) builds a database of two loci, and genotypes an invented sample with it. For local execution, start
`gwflow -b local workers -n 2 --max-memory 4g` in the same directory first,
and pass `-b local` before each subcommand. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-locityper` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

All targets share one Apptainer image. The starter has one Conda environment
in [envs/runtime](images/runtime/envs/runtime). Add another when tools need
incompatible dependencies. Each directory under `images/runtime/envs/` maps
to `/opt/conda/envs/<directory>` in the image. Use a lowercase letter followed
by lowercase letters, digits, underscores, or hyphens.

For example, to add a separate environment for jq, create
`images/runtime/envs/json/environment.yml` with these contents.

```yaml
name: json
channels:
  - conda-forge
  - nodefaults
dependencies:
  - jq
```

Write the explicit SHA-256 lock on x86-64 Linux, from the repository root.

```bash
./dev lock packages/tools/gwflow-ont-locityper/images/runtime/envs/json
```

Review and commit both files. The build copies the entire `envs/` directory
into the public image and installs from the locks. Keep credentials, private
channels, and unrelated files out of this directory.

Use `micromamba run -p` in each target's tracked command. This activates the
chosen environment for the command and its child processes, including any
package activation scripts. The image sets no global default. For example, with
`input.json` staged and `output.json` declared as an output, use

```python
target << "micromamba run -p /opt/conda/envs/json jq -S . input.json > output.json"
```

For a pipeline, run the whole shell under one activation so every stage
uses the same environment. Enable `pipefail` to propagate failures.

```python
import shlex

pipeline = "jq -c '.[]' input.json | jq -s . > output.json"
target << shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/json",
                      "bash", "-euo", "pipefail", "-c", pipeline])
```

Add a probe such as `micromamba run -p /opt/conda/envs/json jq --version` to `%test` in
[Apptainer.def](images/runtime/Apptainer.def). Update the sample probe and
Task if you rename or remove `runtime`.

Rebuild and [test the checkout](#test-a-checkout). CI verifies each embedded
lock and the installed packages in its own prefix. Changing any environment
changes the fingerprint of the shared image.
