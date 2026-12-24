# gwflow-ont-locityper

Two Tasks that prepare [Locityper](https://locityper.vercel.app) 1.8.2, which genotypes hard loci with the haplotypes of a pangenome.

| Task | Runs | Retains |
| --- | --- | --- |
| `kmer_counts` | Once for each genome | `counts` (`counts.jf`), the 25-mers that the genome has more than once |
| `locus_database` | Once for each pangenome and list of loci | `database` (`database.tar`), the haplotypes of every sample at each locus |

Both also retain `versions` (`versions.json`). To genotype a sample, Locityper needs the counts, the genome, and the unpacked database.
There is no Task for that yet.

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

The tests run the real tools on a synthetic genome of 41,500 bases with three samples, and compare every haplotype with the sequence it was made
from. A human genome has not been tried, so the default resources are guesses.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) builds a database of two loci. For local execution, start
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
