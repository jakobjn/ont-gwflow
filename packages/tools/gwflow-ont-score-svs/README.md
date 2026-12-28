# gwflow-ont-score-svs

Scores the structural and copy-number variants of a callset against a truth set, for each stratum and length. Truvari 5.5.0, bcftools 1.25.

| Task | What it compares | Use it for |
| --- | --- | --- |
| `truvari_scores(calls=, benchmark=, reference=, parameters=TruvariParameters(min_sv_length=), ...)` | The place, the length, and the bases, with Truvari | Every VCF of structural variants |
| `overlap_scores(calls=, benchmark=, reference=, parameters=OverlapParameters(min_length=), ...)` | Only which bases have more or fewer copies. This is our own program. | The callers of the read depth, and any VCF beside them |

`calls` is `VariantCalls(callset, vcf, origin, filters=("PASS", "."))`. For `overlap_scores`, it can also be `DepthCalls(callset, cnvs, origin, caller=None)`, the document of
[gwflow-ont-cnv-merge](../gwflow-ont-cnv-merge), either merged or for one of its callers. Both Tasks retain the same files:

| Output | File | Content |
| --- | --- | --- |
| `scores` | `scores.json` | [Counts, recall, and precision](../../types/gwflow-ont-scores/README.md#scores-of-structural-and-copy-number-variants) for each stratum, type, and length |
| `events` | `events.tsv.gz` | [One line for each variant](../../types/gwflow-ont-scores/README.md#the-table-of-events) of the truth and of the calls, with its result |
| `versions` | `versions.json` | |

## What counts

- **A variant is found also if its genotype is wrong or missing.** The genotype has counts of its own. A call with `./.` or `0/0` stays a call, because the caller did report it.
- A call is judged if at least half of it is in the confident regions. A variant of the truth is judged only if all of it is inside one confident region, which is the rule of GIAB.
- A variant is in a stratum if at least half of it is. For an insertion, the two bases around it count, so one of them is enough.
- Only records whose FILTER has no other values than `filters` are calls.
- `input` in the scores counts everything that was left out, by reason.

| Case | `truvari_scores` | `overlap_scores` |
| --- | --- | --- |
| A duplication | Compared as the insertion of a copy, as the truth writes it | An insertion counts as a duplication if at least half of its words of 21 bases are in the reference beside it. Other insertions are left out. |
| A copy-number variant of the read depth in a merged VCF, whose `CALLERS` are only QDNAseq, CNVpytor, and Spectre | Left out, because its ends are those of large bins | Compared |
| An inversion, a breakend, or another type | Not judged, because the truth has none. `without_truth` counts them. | Not judged |
| An insertion with a length, but without bases | The place and the length decide | Left out |
| A true variant that is a little shorter than the limit | Explains a call that is a little longer | Counts for the bases that it covers |
| Two calls of one event | One is false | Both are true |

## Why Truvari does not decide alone

Truvari only says which calls and which variants of the truth belong together. By itself it would hide errors of the callers:

| Truvari 5.5.0 | Here |
| --- | --- |
| Leaves out calls above 50 kb without a word | No upper limit |
| With confident regions, leaves out every call that is not inside one of them. Long false calls rarely are. | Compares everything near the confident regions, and applies them afterwards |
| Accepts bases with a similarity of 0.7. It divides the differences by the length of both alleles together, so **two unrelated insertions of one length have a similarity of 0.65 to 0.8.** | 0.8. On three chromosomes with real calls, this changed 4 of 1,402 judged calls. |
| `refine` declares all calls of a region true if no difference of 50 bases is left after it aligned the haplotypes. A false insertion disappears where the alignment splits it. | The bases that are left over are charged to the open variants, from the shortest on. A variant stays wrong if more than 30% of its length is charged to it. So at least as many calls count as false as there are false calls. |
| `--pick ac`, as GIAB recommends, leaves out calls without an alternative allele in the genotype | They get the genotype `0\|1` for the comparison, and keep their own for the counts |

`refine` helps where a repeat has several ways to write the same alleles. The columns with `_refined` say how many variants match only because of it. It is not used for a region with an allele above 10 kb,
or with a call without bases. It puts all calls without a phase on one copy, so some right calls stay false.

`refine` aligns alleles with abPOA in the same process. MAFFT and WFA are other choices of Truvari, and are not used.

## Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `min_sv_length` | none | Shorter variants have no counts. Use the limit of the callers. |
| `max_distance` | 2000 | The longest distance between the ends of a call and those of the truth. GIAB recommends it for v5.0q. |
| `min_length_similarity` | 0.7 | The shorter length divided by the longer one |
| `min_base_similarity` | 0.8 | As Truvari calculates it. See above. |
| `min_length` | none | For `overlap_scores`: shorter variants have no counts. Use a length that the callers of the read depth can see. |
| `min_overlap` | 0.5 | A call is true if at least this share of its bases has the same change in the truth. A variant of the truth is found if such calls cover at least this share of it. |

## What was tested

- The tests run the real Truvari on 28 constructed cases, and `overlap_scores` on 16, and compare every count with values that were worked out by hand. See
  [test_scores.py](tests/integration/test_scores.py). Some have bases such as `B`, which GRCh38 has at a few places.
- By hand, once, on chr20 to chr22 with GIAB v5.0q and the public Sniffles2 calls of Oxford Nanopore for HG002 (`giab_2025.01`, sup): `truvari_scores` found 87% of the deletions and 89% of the
  insertions, with a precision of 96% and 97%. It took 27 seconds and less than 2 GB, most of it for the strata.
- By hand, once: both Tasks read the final callset that [gwflow-ont-support-tiers](../gwflow-ont-support-tiers) wrote for its example, for each tier, and every count was as worked out before.
- **It has not run on a whole genome.** The default resources are estimates.

## Licenses

| Tool | License |
| --- | --- |
| Truvari | MIT |
| abPOA with its Python package pyabpoa | MIT |
| MAFFT, in the image as a dependency of Truvari | BSD-3-Clause |
| pywfa, in the image as a dependency of Truvari | MIT |
| bcftools | MIT or GPL-3.0 |

The image is the same as that of [gwflow-ont-sv-consensus](../gwflow-ont-sv-consensus), so both share one file. It also has kanpig, which is not used here.

## Install for a workflow

Use the exact Conda command from a published release. The package supplies
a digest-pinned public GHCR image. Set `GWFLOW_IMAGE_CACHE` to an absolute
directory shared by the submission host and workers. A staged SIF passed
as `image=` takes precedence. Development builds require that path.

The [example](example/workflow.py) has an invented genome and callsets, which [make_callsets.py](example/make_callsets.py) wrote. Set `WORKFLOW_SIF` to the
absolute path of your image when using a development build.

## Test a checkout

Run `./dev check gwflow-ont-score-svs` from the repository root. It installs this package and builds its image,
then runs the unit tests and the example on local workers. See the repository's
[contributor instructions](../../../AGENTS.md).

## Change the runtime

Edit [environment.yml](images/runtime/envs/runtime/environment.yml), and write its lock from the repository root. Change that of gwflow-ont-sv-consensus in the same way, or the two no longer share an image.

```bash
./dev lock packages/tools/gwflow-ont-score-svs/images/runtime/envs/runtime
```
