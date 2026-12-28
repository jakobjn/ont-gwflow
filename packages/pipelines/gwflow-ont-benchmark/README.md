# gwflow-ont-benchmark

Scores every caller of production and every merged callset on GIAB genomes. It takes public alignments, or GIAB genomes that the laboratory sequenced itself, brings their reads to a chosen depth, runs
the Tasks of production on them, and compares the calls with the truth. It also counts the errors that the callers have in common, and compares [alignment arms](#compare-the-arms).

```mermaid
flowchart LR
  BAM["Public alignment"] --> reset
  uBAM["Delivery of the laboratory"] --> delivery --> reset
  reset --> intake --> align --> callers["deepvariant, longcalld, sv, cnv"] --> backbone --> phase
  align --> karyotype --> callers
  align --> unlimited["cutesv_unlimited, svpg_unlimited"]
  callers & backbone & phase --> small["prepare, then happy, vcfdist, and phase_errors"]
  callers & backbone & unlimited --> large["truvari and overlap"]
  T["Truth sets, strata"] --> small & large
  small & large --> error_overlap
  callers --> counts
```

- **It uses the packages of production**, with the same [science profile](../../types/gwflow-ont-science-profile), and has no copy of their code. Production uses nothing of the benchmark.
- **It has no gates.** Every genome is scored, whatever its quality, because a gate would hide the bad results.
- **It has its own list of accepted basecall models**, [basecall-models.json](src/gwflow_ont_benchmark/basecall-models.json). The public reads have the model v5.0.0, which production refuses. Each pair names
  its DeepVariant model, and there is no default.
- **The reads cannot get into production.** It refuses aligned files, files that were reset or downsampled, and the run IDs of the public reads. See [gwflow-ont-giab-reset](../../tools/gwflow-ont-giab-reset).

## Run a campaign

A campaign has one purpose, one depth, one seed, and one list of arms. Use a new run directory for each. The reads of a second depth or seed would otherwise replace those of the first.

1. **For the numbers that a report quotes, sequence a GIAB genome like a sample of a patient.** See [below](#reads-of-the-laboratory). To choose rules and arms, download the public alignments.
   [public-reads.json](../../types/gwflow-ont-samples/src/gwflow_ont_samples/public-reads.json) lists 14 of them, with URLs and checksums. Each has about 100 GB.
   Read [what a person must decide](#what-a-person-must-decide) first.
2. Fetch the release `GRCh38_GIABv3` with [gwflow-ont-reference](../gwflow-ont-reference). It has the truth sets and the strata.
3. Write `study.json` in the run directory:

```json
{
  "schema_version": 2,
  "purpose": "fit",
  "depth": 30,
  "seed": 1,
  "genomes": [{
    "key": "HG002",
    "runs": [{
      "key": "R1", "run_id": "de8117b1abf27d6d4ac91526772636b9a5ca7fde",
      "path": "/shared/giab/PAW70337/calls.sorted.bam", "checksum": "md5:065602389e6ff232fc7ec24a7e6e4e90"
    }]
  }]
}
```

4. Copy [workflow.py](example/workflow.py) and [site.toml](example/site.toml) there, and check the campaign.

```bash
gwflow-ont-benchmark validate study.json --bundle /shared/GRCh38_GIABv3/bundle.json
```

   This compares every file of the bundle with its checksum, also the truth sets. **The workflow compares only their sizes, so check the bundle here.** Of a published alignment, it reads only the header and the end. The first
   job compares its checksum.

5. Run it with `gwflow run`, as production.

`depth` has no default. It is the depth of the reads, not of the alignment, and must not be above what they have.
[How it is measured](../../tools/gwflow-ont-giab-reset/README.md#downsample).

### Reads of the laboratory

A run can also be what the sequencer wrote, with several files. Name them as in the run manifest of production, and give the sample ID that was entered on the sequencer:

```json
{
  "key": "R1", "run_id": "5b2a4a27-9d3c-4a1e-8a35-0d2e9b9b2f10", "sample_id": "CONTROL-7",
  "files": [
    {"path": "PAW12345_pass_0.bam", "format": "uBAM", "sha256": "…"},
    {"path": "PAW12345_pass_1.cram", "format": "uCRAM", "sha256": "…"}
  ]
}
```

- `validate` reads these files to their end, with [the check of production](../../tools/gwflow-ont-read-intake). So run it as a Slurm job, with `--jobs`, and with `--image` for uCRAM files. It also refuses a genome with less depth than the campaign asks for.
- **It cannot see which genome was sequenced.** `sample_id` is only a name. It refuses one that names another GIAB genome.
- The basecall model must be in the [list of the benchmark](src/gwflow_ont_benchmark/basecall-models.json).
- Everything after the downsampling is the same as for a public alignment, with the same depth, seed, and limit for the quality.

`arms` lists the alignment arms, such as `"arms": ["A1", "A2", "A3"]`. Without it, only A3 runs, the arm of production.

## Compare the arms

| Arm | Alignment |
| --- | --- |
| A1 | [vg Giraffe](../../composites/gwflow-ont-align-vg) on a graph of the haplotypes that fit the sample best, with positions on GRCh38 |
| A2 | [minigraph](../../composites/gwflow-ont-align-minigraph) on a graph of structural variants, projected to GRCh38 |
| A3 | [minimap2](../../tools/gwflow-ont-minimap2) on GRCh38 |

[arms.py](src/gwflow_ont_benchmark/arms.py) has everything that depends on the arm: the Task of the alignment and its inputs. All else is the same Task with the same settings, on the same reads. A test compares every
command and every input of the arms. A1 and A2 read only the graphs without HG002, HG005, and NA19240.

1. **Fix the margins before the first campaign.** Copy [criteria.json](example/comparison/criteria.json), and
   [read what they mean](../../tools/gwflow-ont-arm-comparison/README.md#what-the-laboratory-must-decide). Every margin in it is `null`, and it is refused like that.
2. **Run one campaign for each genome**, with `"purpose": "fit"` and all of its arms, in a run directory of its own. All must have the same depth.
3. Write `cpu-hours.json` in each of them. See [below](#cpu-hours).
4. Copy [workflow.py](example/comparison/workflow.py) and [site.toml](example/comparison/site.toml) to a new run directory with your `criteria.json`, name the campaigns in `site.toml`, and run `gwflow run`.
5. Read `results/comparison/comparison.html`. **It changes nothing in production.** To adopt an arm, a person changes production, and measures the new one on HG003.

**Which genomes decide:** HG001, HG002, HG004, HG005, HG006, and HG007. HG003 is the test genome, so a campaign with the purpose `test` can have only one arm, the one that was chosen.
Whoever sees HG003 in several arms has nothing left to test the choice with. Large variants decide on HG002 alone, because no other genome has a truth for them.

### Split the work

| Campaign | Tasks | Jobs |
| --- | --- | --- |
| HG002 in one arm | 79 to 82 | 240 to 248 |
| HG002 in three arms | 236 | 712 |
| Another genome in three arms, without large variants | about 146 | about 442 |
| All six genomes in three arms | about 970 | about 2,900 |

These are for a reference without chrX. The human one has a few more, for CNVpytor.

- **Split by genome, never by arm.** The reads, the truth, and the software are the same in all arms only within one campaign. The comparison refuses a genome that is in two of them.
- Start with HG002, because it is the only one with large variants. A campaign can be compared alone.
- **Commands take minutes when a campaign is finished,** because gwflow checks every result again. For HG002 in three arms, `gwflow status` and a `gwflow run` with nothing left to do took 3 minutes each, on a workstation with placeholder tools and a local disk. Nobody has measured this on a cluster.
- A genome can have fewer arms than the others. Each comparison uses the genomes that have both of its arms. But each arm needs at least one genome with every score that the criteria name, or the
  comparison is refused. So A2 can run on HG002 alone.

### CPU hours

```bash
gwflow-ont-benchmark cpu-hours --since 2027-01-10
```

Run this in the run directory of a finished campaign, on the machine where you submit jobs, as the same user. `--since` is a day before the first job. It reads the accounting of Slurm, `sacct`, because a
Task cannot know what its own job cost, and nothing in gwflow knows it.

| Number | Meaning |
| --- | --- |
| `reserved` | Cores times hours of the jobs that finished. This is what the cluster lost to others. |
| `used` | The hours in which these jobs used a core |
| `lost` | The reserved hours of jobs that failed, or that Slurm started again. They are in no other number. |

- **What counts for an arm:** all jobs of its alignment, also the k-mers and the haplotypes of A1 and the projection of A2, and all later steps of production until the phase. An arm can make a caller slower.
- **What does not count:** the reset and the intake, which all arms share, the scorers, the callers without a limit, and what it takes to build a graph and its indexes once.
- The hours depend on the cores in `site.toml`. The values there for A1 and A2 are guesses.
- **It has not run with a real Slurm.** The tests have a stand-in for `sacct` that follows [its documentation](https://slurm.schedmd.com/sacct.html).

### What makes the comparison unfair

The page says this too. What to look for is in [arms.py](src/gwflow_ont_benchmark/arms.py).

- **The callers are made for minimap2.** They use fixed limits for the mapping quality, and nobody chose them for vg or minigraph. DeepVariant's model may have learned from alignments of minimap2.
- **vg writes no supplementary records.** The callers of structural variants use them to see long variants.
- **The second look reads the graph of A1 in every arm.** It cannot tell the arms apart by itself, and it is no new evidence for A1. So `tiers_pass` is in `criteria.json` too.
- **The phase is not compared.** LongPhase reads the alignment and the methylation of each arm, so its result can differ. Read `phase_errors/phase.json` of each arm. The criteria can name
  `phased` with `vcfdist`, but that sees only the phase of close variants.

## What a person must decide

- **The license of the public reads.** They are under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), as [the registry of open data on AWS](https://github.com/awslabs/open-data-registry/blob/main/datasets/ont-open-data.yaml) states.
  This excludes commercial use. Is the validation of a clinical pipeline allowed? Decide before the first download.
- **The model of DeepVariant.** Both accepted pairs assume that `ONT_R104` fits reads of version 5. DeepVariant's documentation does not say so.
  [What it says](../../tools/gwflow-ont-deepvariant/README.md#the-model-for-reads-of-version-5). The scores show how well the model does, but only for v5.0.0.

## HG003 is the test genome

Rules, thresholds, and arms are chosen with `"purpose": "fit"`. Then HG003 shows with `"purpose": "test"` how good they are. So HG003 must not take part in any choice.

- `validate` and the workflow refuse HG003 for `fit`, and every other genome for `test`. So they cannot be in one campaign.
- `validate` compares the read groups of every file with its genome and run ID, and a public run also with the published checksum. So a file of HG003 under another name is refused.
- Every scores document states the purpose.
- **This cannot stop somebody who looks at the scores of HG003, changes a rule, and measures again.** Count how often you use it.

See also [what limits this test](../../types/gwflow-ont-scores/README.md#hg003-is-the-test-genome).

**Only HG002 has a truth for structural and copy-number variants.** The bundle has no such truth for HG003 and the others, so only their small variants are scored. Rules for large variants that
are chosen on HG002 cannot be tested on a genome that was kept back.

## What is scored

| Callset | Small variants | Large variants | What it is |
| --- | --- | --- | --- |
| `deepvariant`, `longcalld` | yes | | The callers |
| `longcalld_sv`, `sniffles2`, `cutesv`, `svpg` | | yes | The callers |
| `cutesv_unlimited`, `svpg_unlimited` | | yes | The same callers without their limit of 100 kb. Only the benchmark runs them. |
| `consensus` | | yes | The structural variants of the four callers, combined |
| `merge` | yes | yes | All callsets in one, before the tiers. It has no filter, so everything counts. |
| `tiers_pass`, `tiers_check` | yes | yes | The callset before the second look on the pangenome graph, with only the variants of one tier |
| `resolve_pass`, `resolve_check` | yes | yes | **The final callset,** after the second look, with only the variants of one tier |
| `phased` | only the phase | | The variants of `resolve_pass` with the phase of LongPhase |
| `read_depth`, `qdnaseq`, `cnvpytor` | | only `overlap` | The copy-number variants of the read depth, merged and by caller |

- Small variants go to hap.py and vcfdist, and large ones to Truvari and to a comparison by covered bases, `overlap`. Their READMEs say what each counts:
  [small](../../tools/gwflow-ont-score-small/README.md), [large](../../tools/gwflow-ont-score-svs/README.md). `overlap` starts at the length of one bin of the read depth, which is 10,000 bases.
- **The recall of `resolve_pass` is what the pipeline finds without a person.** The precision of `resolve_check` is how often a person who looks at such a variant finds a real one. Its recall says nothing.
- **To see what the second look changes**, compare `resolve_pass` with `tiers_pass`. More `calls_tp` is its gain. If `calls_fp` grows with it, or `wrong_genotype`, the graph repeats mistakes of the callers, and
  `graph_error_mode` in the science profile must be `none`. Look at `HG002/A3/backbone/verdict` first: if the genome has more regions than the cap, the scores are those of a part of the second look.
- **To see if the phase is right,** read `errors` and `error_rate` in `HG002/A3/scores/phased/phase_errors/phase.json`.
  [What they count](../../tools/gwflow-ont-score-small/README.md#is-the-phase-right). A short block has few errors, so also read the length of the blocks and the numbers of phased variants in `HG002/A3/phase/metrics.json`.
  LongPhase makes a block even where its reads contradict each other. To see if a limit can find these places, compare `PHASE_VOTES` in the phased callset beside each line of `errors.tsv` with that of the other variants.
- **To choose the values of `phase` in the science profile**, run the benchmark once for each choice: with `check` in `tiers`, and without the methylation. The phase of structural variants is not scored.
- **To see what the limit of 100 kb hides**, compare the rows of the length `100000+` of `cutesv` and `cutesv_unlimited`, and the same for SVPG. `calls_fp` has the false calls.
- **HG002 has few long variants**: one deletion above 100 kb and 71 from 10 to 100 kb in the confident regions. So the recall of the read depth is uncertain, and its false calls say more.
- SVPG reads the graph `loo_minigraph_gfa`, and the second look reads `loo_vg_graph` with its indexes and chromosome files (`loo_vg_graph_chr1` through `loo_vg_graph_chrY`). Both were built without HG002. The graphs of production have HG002 in them, which would give both a part
  of the truth. A bundle without one of these files is refused.
- **Two kinds of results have no scores yet.** The bundle has a truth for the mosaic variants of HG002, and `loo_locityper_db`, a database of Locityper without the genomes of the benchmark. But nothing scores the mosaic variants of
  longcallD or the results of Locityper. So nobody knows how good these are, and no scorer has been chosen.
- **Spectre is off, as in production.** Its scores appear in `spectre` as soon as the science profile switches it on.
- For another callset, add one line to `stages` in [register.py](src/gwflow_ont_benchmark/register.py).

## Which errors the callers share

The [tiers](../../tools/gwflow-ont-support-tiers/README.md#the-two-tiers) pass a variant if two callers with different error modes have it. `errors` shows whether that is right.
[How to read the numbers](../../tools/gwflow-ont-error-overlap/README.md#how-to-read-it).

| Directory | Pairs of | What a person must judge |
| --- | --- | --- |
| `errors/small` | DeepVariant and longcallD | Are they independent? If not, `deepvariant_error_mode` in the science profile must be `phased_consensus`. |
| `errors/svs` | Sniffles2, cuteSV, SVPG, and longcallD | Do the first three share their errors, SVPG too? Is longcallD independent of them? |
| `errors/large` | The read depth and these four | Is the read depth independent of them? cuteSV and SVPG are the ones without the limit, because the others cannot make an error above it. |

## chrX

`counts` measures `chrx_relative_heterozygosity` and `chrx_difference_from_karyotype` from the calls of longcallD, [as in production](../../tools/gwflow-ont-call-qc/README.md#heterozygosity-of-chrx). The limit of the second gate,
`flag_chrx_difference`, comes from another caller. Compare it with a man, HG002, and a woman, HG001 or HG004, before you rely on it.

## Results

| Directory | Content |
| --- | --- |
| `HG002/delivery` | The reads of the laboratory that reach the quality limit, before the downsampling |
| `HG002/reset` | The unaligned reads at the chosen depth, and `depth.json` |
| `HG002/A3/scores/<callset>/happy`, `…/vcfdist` | The [scores](../../types/gwflow-ont-scores/README.md#scores) of the small variants for each stratum, and every variant with its result and strata |
| `HG002/A3/scores/phased/phase_errors` | The places where the phase is wrong |
| `HG002/A3/scores/<callset>/truvari`, `…/overlap` | The [scores](../../types/gwflow-ont-scores/README.md#scores-of-structural-and-copy-number-variants) of the large variants for each stratum and length, and every variant with its result |
| `HG002/A3/scores/<callset>/calls`, `HG002/truth` | The small variants as the scorers got them |
| `HG002/A3/errors/small`, `…/svs`, `…/large` | The errors that each two callers have in common. `overlap.tsv` is for a person. |
| `HG002/A3/counts` | The numbers that the second gate of production judges |
| The others | As in production, without the verdicts of the two gates |

`A3` is the [arm](#compare-the-arms). The results of A1 and A2 are beside it. [How the scorers treat each case](../../tools/gwflow-ont-score-small/README.md#how-each-case-is-treated).

The strata are all files of the bundle whose names start with `benchmark_stratum_`. The truth of HG002 is v5.0q, a draft with chrX and chrY. That of the others is v4.2.1, which has only chr1 to chr22.
So `chrX_PAR` and the like have no truth for them, and the scores say so.

[gwflow-ont-acceptance](../../tools/gwflow-ont-acceptance) decides with the scores of HG003, and with variants that another method confirmed in patients, what a laboratory can claim. It counts no
scores with the purpose `fit`.

## Licenses

- The public reads are under CC BY-NC 4.0. See [what a person must decide](#what-a-person-must-decide).
- The truth sets are under the NIST data use policy, and the strata are free for reuse.
- hap.py and rtg-tools have the BSD-2-Clause license, and vcfdist GPL-3.0. Truvari has the MIT license, and so has abPOA, which it uses to align alleles.

## What was tested

- One test runs the pipeline from `validate` to the scores of DeepVariant and longcallD and their common errors, on the alignment of an invented man with 288 known SNPs in the confident regions. All tools are the
  real ones, except for DeepVariant, which has a [stand-in](../../tools/gwflow-ont-deepvariant/README.md#test-a-checkout). Both scorers must count all of them as found for both callers, and no call as false.
  Then it compares these scores with a copy of them that has the name of another arm.
- A second one starts from two invented flow cells of a laboratory, with two uBAM files and one uCRAM file, and ends with the scores of hap.py for both callers.
- **The arms A1 and A2 are only planned here.** Their composites have run on invented graphs, but no caller has run on their alignments in a test. By hand, once, mosdepth, longcallD, Sniffles2, and cuteSV
  opened both without an error, with plain commands and not as Tasks. The alignment of A2 had three reads, so this says nothing about its calls. DeepVariant, SVPG, and the CNV callers were not tried.
- By hand, once, the comparison read the output of all four real scorers.
- **No arm has run on a real genome.** The numbers of Tasks and jobs above were counted from the plan with the tiny reference. Those with "about" were calculated from it.
- **The Tasks of the large variants, the merge, and the tiers are only planned here.** The tests check which file and which filter every scorer gets. By hand, once, all four scorers read the final callset of the example of
  [gwflow-ont-support-tiers](../../tools/gwflow-ont-support-tiers), and that of [gwflow-ont-backbone](../../composites/gwflow-ont-backbone) after its second look, and every count was as worked out before.
- [gwflow-ont-score-svs](../../tools/gwflow-ont-score-svs) and [gwflow-ont-error-overlap](../../tools/gwflow-ont-error-overlap) run on constructed callsets, and compare every count with values that were worked out by hand.
- Another test checks that production's reader of deliveries refuses the reads before and after the reset.
- [gwflow-ont-score-small](../../tools/gwflow-ont-score-small) runs both real scorers on constructed callsets with harder cases, such as indels and wrong genotypes.
- longcallD drops a variant that is seen on one strand only. With reads of one strand, it found 3% of the same SNPs. So give invented reads both strands.
- **It has not run on a real genome, and not with the real DeepVariant.** The times and sizes in `site.toml` are estimates.

## Test a checkout

Run `./dev check gwflow-ont-benchmark` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
