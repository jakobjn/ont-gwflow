# gwflow-ont-benchmark

Scores the small variants of the production callers on GIAB genomes. It takes public alignments, turns them back into reads at a chosen depth, runs the Tasks of production on
them, and compares the calls with the truth.

```mermaid
flowchart LR
  BAM["Public alignment"] --> reset --> intake --> align --> longcalld & karyotype & deepvariant
  karyotype --> deepvariant
  deepvariant & longcalld --> prepare --> happy & vcfdist
  T["Truth set, strata"] --> happy & vcfdist
```

- **It uses the packages of production**, with the same [science profile](../../types/gwflow-ont-science-profile), and has no copy of their code. Production uses nothing of the benchmark.
- **It has no gates.** Every genome is scored, whatever its quality, because a gate would hide the bad results.
- **It has its own list of accepted basecall models**, [basecall-models.json](src/gwflow_ont_benchmark/basecall-models.json). The public reads have the model v5.0.0, which production refuses. Each pair names
  its DeepVariant model, and there is no default.
- **The reads cannot get into production.** It refuses aligned files, files that were reset, and the run IDs of the public reads. See [gwflow-ont-giab-reset](../../tools/gwflow-ont-giab-reset).

## Run a campaign

A campaign has one purpose, one depth, and one seed. Use a new run directory for each. The reads of a second depth or seed would otherwise replace those of the first.

1. Download the alignments. [public-reads.json](../../types/gwflow-ont-samples/src/gwflow_ont_samples/public-reads.json) lists 14 of them, with URLs and checksums. Each has about 100 GB.
   Read [what a person must decide](#what-a-person-must-decide) first.
2. Fetch the release `GRCh38_GIABv3` with [gwflow-ont-reference](../gwflow-ont-reference). It has the truth sets and the strata.
3. Write `study.json` in the run directory:

```json
{
  "schema_version": 1,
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

4. Copy [workflow.py](example/workflow.py) and [site.toml](example/site.toml) there, and check the campaign. This reads only the headers of the alignments.

```bash
gwflow-ont-benchmark validate study.json
```

5. Run it with `gwflow run`, as production.

`depth` has no default. It is the depth of the reads, not of the alignment, and must not be above what they have.
[How it is measured](../../tools/gwflow-ont-giab-reset/README.md#downsample).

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

## Results

| Directory | Content |
| --- | --- |
| `HG002/reset` | The unaligned reads at the chosen depth, and `depth.json` |
| `HG002/A3/scores/<caller>/happy`, `…/vcfdist` | The [scores](../../types/gwflow-ont-scores/README.md#scores) for each stratum, and every variant with its result and strata |
| `HG002/A3/scores/<caller>/calls`, `HG002/truth` | The small variants as the scorers got them |
| The others | As in production, without the verdict |

`A3` is the arm: reads aligned with minimap2. [How the scorers treat each case](../../tools/gwflow-ont-score-small/README.md#how-each-case-is-treated).

The strata are all files of the bundle whose names start with `benchmark_stratum_`. The truth of HG002 is v5.0q, a draft with chrX and chrY. That of the others is v4.2.1, which has only chr1 to chr22.
So `chrX_PAR` and the like have no truth for them, and the scores say so.

## Licenses

- The public reads are under CC BY-NC 4.0. See [what a person must decide](#what-a-person-must-decide).
- The truth sets are under the NIST data use policy, and the strata are free for reuse.
- hap.py and rtg-tools have the BSD-2-Clause license, and vcfdist GPL-3.0.

## What was tested

- One test runs the whole pipeline, from `validate` to the scores, on the alignment of an invented man with 288 known SNPs in the confident regions. All tools are the real ones, except for DeepVariant,
  which has a [stand-in](../../tools/gwflow-ont-deepvariant/README.md#test-a-checkout). Both scorers must count all of them as found for both callers, and no call as false.
- Another test checks that production's reader of deliveries refuses the reads before and after the reset.
- [gwflow-ont-score-small](../../tools/gwflow-ont-score-small) runs both real scorers on constructed callsets with harder cases, such as indels and wrong genotypes.
- longcallD drops a variant that is seen on one strand only. With reads of one strand, it found 3% of the same SNPs. So give invented reads both strands.
- **It has not run on a real genome, and not with the real DeepVariant.** The times and sizes in `site.toml` are estimates.

## Test a checkout

Run `./dev check gwflow-ont-benchmark` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
