# gwflow-ont-gated-calls

Calls the variants of an aligned sample with every caller, counts the calls, and stops the sample if they cannot be right. This is one Composite Task.

**This gate finds broken callsets. It does not replace the check of the contamination.** It stops a sample only for values that no usable human genome has. A mixture of two people usually
gives a flag here at most.

| Child | Package | What it does |
| --- | --- | --- |
| `deepvariant` | [deepvariant](../../tools/gwflow-ont-deepvariant) | Calls small variants |
| `longcalld` | [longcalld](../../tools/gwflow-ont-longcalld) | Calls small, structural, and mosaic variants |
| `sv` | [sv-evidence](../gwflow-ont-sv-evidence) | A Composite Task: calls structural variants three more times, and combines them with those of longcallD |
| `cnv` | [cnv-evidence](../gwflow-ont-cnv-evidence) | A Composite Task: calls large copy-number variants from the read depth |
| `counts` | [call-qc](../../tools/gwflow-ont-call-qc) | Reads the callsets once, and [defines every metric](../../tools/gwflow-ont-call-qc/README.md#what-each-metric-is) |
| `verdict` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Retains the [verdict](../../types/gwflow-ont-samples/README.md#verdict) on all metrics. It always succeeds. |
| `gate` | [quality-gate](../../tools/gwflow-ont-quality-gate) | Fails with `QUALITY STOP` if the verdict says stop |

**A Task that reads any output of this composite waits for the gate, and never runs after a stop.** That holds for a step that needs one callset only. So read every callset from here, and
register no caller a second time.

**After a stop, all callsets stay.** The files of every child, also of the children of `sv` and `cnv`, are in the results directory of the sample, together with the verdict. `gwflow clean` keeps
them. The other samples are not affected.

## Outputs

`verdict` is the verdict. Every other output has the alias of its child in front: `deepvariant_vcf`, `longcalld_small_vcf`, `sv_consensus_vcf`, `cnv_cnvs`, `counts_metrics`, and so on.

The callers keep the folders `deepvariant`, `longcalld`, `sv`, and `cnv` under `result_dir`, and the three checks are in `calls`. So `result_dir` can be the folder of the
[gated alignment](../gwflow-ont-gated-alignment), which has a verdict of its own.

## Checks

The limits come from `GateParameters`, and the actions are in [rules.py](src/gwflow_ont_gated_calls/rules.py).

| Metric | Stop | Flag |
| --- | --- | --- |
| `snvs` | None, or above `stop_many_snvs` | Above `flag_many_snvs` |
| `autosomes_without_snvs`, `longcalld_autosomes_without_snvs` | Above 0 | |
| `ti_tv_ratio` | Below `stop_low_ti_tv`, or above `stop_high_ti_tv` | Below `flag_low_ti_tv`, or above `flag_high_ti_tv` |
| `het_hom_ratio` | **Never** | Below `flag_low_het_hom`, or above `flag_high_het_hom` |
| `chrx_difference_from_karyotype` | **Never** | Above `flag_chrx_difference` |

`provisional` in `GateParameters` names the values that have not been validated. The verdict marks every check that uses one of them.

### A chromosome without any SNV

**This is an error at every depth, so its limit is 0 and no parameter.** Everyone has SNVs on each of chr1 to chr22. A child of related parents, or a person with both copies of a chromosome from one
parent, has homozygous ones, and they count too. So data were lost: a job for a part of the genome, or the end of a file.

- In the [20 public callsets](../../tools/gwflow-ont-call-qc/README.md#heterozygosity-of-chrx) from nanopore reads, every autosome had at least 65,800 sites with an SNV, and at
  least 21,800 homozygous ones.
- longcallD needs five reads at a position in the science profile. By a Poisson model, a sample with a mean depth of only 1x still has about 200 such SNVs on the smallest
  chromosome. Chance can empty a chromosome only far below that, where no sample can be used.
- If both callers lack the same chromosome, its reads are missing. If only one does, that caller lost it.
- **A chromosome that lost most of its SNVs, but not all, still passes.** chrX and chrY are not checked, because people differ in the copies that they have.

### What else can cause a value

| Value | Not an error of the calls | An error |
| --- | --- | --- |
| No SNV on an autosome | | Lost data |
| Many SNVs | African ancestry, three sets of chromosomes | DNA of another person, false calls |
| Low ratio of transitions | | Errors at random |
| High ratio of transitions | | Damaged DNA |
| Few heterozygous SNVs | **Related parents**, some ancestries, two copies of a chromosome from one parent | Few reads, of which one of two alleles is missing |
| Many heterozygous SNVs | Parents of different ancestry, three sets of chromosomes | DNA of another person |
| chrX does not fit the karyotype | Two copies of chrX that are alike, cells with different karyotypes | DNA of another person, a wrong karyotype, or calls and depth from different people |

So related parents, ancestry, and an unusual karyotype never stop a sample.

### What has no limit

**No limit assumes a sequencing depth.** The verdict shows these values as information, because no published range holds at every depth:

- `callable_fraction`. A shallow sample has fewer bases with a confident genotype.
- A low number of `snvs` that is not 0, and the numbers of small insertions and deletions. A shallow sample lacks calls.
- The numbers of structural and mosaic variants. cuteSV, SVPG, and longcallD need a fixed number of supporting reads.
- The numbers of copy-number variants. They depend on the depth and on the size of the bins.
- `chrx_relative_heterozygosity`, which is the value behind the check of chrX.

So a callset that lacks many variants can pass. `limitations` in every verdict says that.

### Checks that cannot run

They are `not_assessed`, with the reason, and the outcome is then a flag at best. The most frequent reason is a karyotype that is `not_confident`, because the reference bundle lacks
`depth_regions`: then nothing can be compared with chrX, but its heterozygosity is still in the verdict. The other reasons are in
[the definitions](../../tools/gwflow-ont-call-qc/README.md#no-value-rather-than-a-wrong-one).

## Privacy

The counts, the ratios, and the flags describe a person, and a low ratio can show that the parents are related. They are in the verdict and in `metrics.json`, which other users cannot read. The job log
of the gate names no check, and is the same after a pass and after a flag.

## Resources and images

`resources` and `images` are mappings by child. For `sv` and `cnv`, both are keyed by their children too. The values in `resources` hold plain options, as in a site profile. Missing and
unknown children are refused.

A changed limit repeats only `verdict` and `gate`. `min_callable_genotype_quality` and `min_snvs_for_ratios` repeat `counts` too. No limit calls the variants again.

## Tests

All tools but DeepVariant run on invented reads of a small genome: a man, the same man with the karyotype of a woman, and one without any variant on a whole chromosome, who is stopped. A
[stand-in](../../tools/gwflow-ont-deepvariant#test-a-checkout) takes the place of DeepVariant, because its image has 2 GB. QDNAseq and Spectre do not run. No real reads were used. The
[example](example/workflow.py) has the man, and limits that fit him in [profile.toml](example/profile.toml). [make_files.py](example/make_files.py) wrote its files. Development builds need the images of the
tool packages in an `[images]` table there.

Run `./dev check gwflow-ont-gated-calls` from the repository root. It installs this package and builds the images of the tool packages,
then runs the tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).
