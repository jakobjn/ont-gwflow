# gwflow-ont-integration

Puts everything that was found in one sample into one callset, and lists what nobody could judge. It runs no caller. Two Python programs of this package do the work, with bgzip and tabix of htslib 1.25.

[gwflow-ont-integrated-callset](../../types/gwflow-ont-integrated-callset) explains every file and every name in them, and what a reader may conclude. This page says how the files are made.

`integration(evidence=Evidence(...), reference=Reference(genes_gff3=, par_regions=), parameters=IntegrationParameters(...), resources=, image=)` retains the files of `IntegratedCallset` under the names of its fields, and
`metrics` and `versions`.

`Evidence` has the phased and the mosaic callset with their tiers, the gVCF file of DeepVariant, the documents of the read depth and of the karyotype, the two tables of the phase, and **the result of every module, also of those that did not run**.
The Task cannot see that a module is missing, so take them all from [gwflow-ont-targeted-modules](../../composites/gwflow-ont-targeted-modules).

| Job | What it does |
| --- | --- |
| `cover` | Reads the gVCF file once, and lists every place where DeepVariant is not sure |
| `integrate` | Everything else. It reads the callset twice, because a deletion or a conflict concerns records before and after it. |

## How a record gets its last tier

The tier of [gwflow-ont-support-tiers](../gwflow-ont-support-tiers) can only become lower here. `PASS` becomes `check` for one of these reasons, and the record names all that apply. **No record is dropped.** The Task fails if the numbers
of records do not add up.

1. **Copies.** The karyotype has no copy there, or one copy, and the genotype has the variant on some copies and not on others.
2. **Modules.** A module decides about this class of variants at this place, and did not find this variant, or gave no answer. A module that is switched off or failed lowers a call like one that found nothing, because its regions are those in
   which the callers of the whole genome are wrong.
3. **Never assessed.** The place touches a region that no module can judge in any sample, also if the variant is far longer.
4. **Calls inside a deletion.** At least `min_calls_against` small variants inside do not fit into the deletion, and they are more than the share `max_share_against` of all that say something about it. Then the deletion is probably wrong.
5. **Deletions.** A variant is inside a deletion that passes, and does not fit into it: the deletion leaves no copy, or leaves one and a small variant is heterozygous there.

**The last tier of a deletion decides about the calls inside.** A deletion can become `check` by each of these reasons. Then it lowers no other call, or a long wrong deletion would hide everything inside. It only makes `ZYGOSITY` uncertain. So the
deletions get their tiers before all other records, and the longest ones first, because one can contain another.

Some things only add a mark:

- A structural variant that is heterozygous inside a deletion of one copy stays as it is. The reads of the deletion count against it, although it is on the other copy.
- Mosaic deletions, and variants in only a part of the cells, are left out of these rules.
- A deletion and a duplication that the read depth shows, and the structural variant that is the same event, stay records of their own, linked by `SAME_EVENT`. They do not count as inside each other.

### Modules that decide, and modules that inform

The regions of a module do not say this, because those of the homozygosity module and of Severus are whole chromosomes. So each locus names the classes about which it decides, in `decides` of its result.

| Module | Decides about |
| --- | --- |
| `never_assessed` | Everything in its regions |
| `mitoscope` | Small and structural variants of chrM |
| `parakit` | Small variants of CYP21A2, and every structural and copy-number variant in the two modules of 33,000 bases that hold it and its pseudogene |
| `repeats` | Small and structural variants in the repeats that the laboratory chose |
| `locityper`, `homozygosity`, `severus`, `modkit` | Nothing. Their findings stand beside the calls. |

**The ends of a structural variant tell whether a module decides.** If it goes over the whole region of a module, and both ends are more than `max_distance` bases away, its ends are in an ordinary sequence, where the callers can be believed.
Then it gets only the mark in `MODULES`. If an end is in the region, or nearer than that, the module decides, because a caller can place an end that far from the real one. So the region of a module must hold the whole repeated sequence. The
common deletion of CYP21A2 is an example: it has 33,000 bases, goes over the whole gene, and has its ends in the two modules around it.

A module can write a finding as a variant. The integration links it with the record that has the same alleles, or that the module names. If there is none, it gets a record of its own with the tier `check`, and `WHY_CHECK` says `module_only`.
Its `CALLERS` is the module, and it has neither `ERROR_MODES` nor a genotype.

## Where nobody can answer

- **Small variants.** The gVCF file of DeepVariant says for each place how sure it is that the sample is like the reference. Below `min_genotype_quality`, there is no answer. Unresolved conflicts, modules without an answer, and chromosomes without a copy are added. The rest is
  `callable.bed.gz`.
- **Structural variants.** No caller says where it could look. So only the places without a read that DeepVariant can use are known, and the same additions. `limitations` in `findings.json` says so.
- **Deletions and duplications by depth.** A place has an answer if at least one caller judged it.
- **`no_usable_reads` does not mean that there are no reads.** For nanopore reads, DeepVariant leaves out those with the mapping quality 0, which fit another place equally well. We ran the real DeepVariant 1.10.0 on invented reads: 20 reads of the mapping quality 0
  give the same record as no reads at all, and reads of the qualities 1 and 3 count. No other file of the integration tells the two apart.
- **Phase.** Everything outside of the blocks, and every part of a chromosome that does not have two copies.

A gene has an answer if all of its bases have one. Its share comes from the same places, so the table and the files can never disagree.

## Parameters

There are no defaults, because these values belong to the [science profile](../../types/gwflow-ont-science-profile).

| Parameter | Meaning |
| --- | --- |
| `min_genotype_quality` | From this genotype quality of DeepVariant, a place is callable. Use the value of the [calls gate](../gwflow-ont-call-qc). |
| `max_distance` | How far an end of a structural variant can be from the real one, in bases |
| `min_calls_against`, `max_share_against` | A deletion becomes `check` if at least this many small variants inside do not fit into it, and if they are more than this share of those that fit or do not fit |
| `confirm` | The rules by which another method has to confirm a call or a finding. At least one. |

A rule is a table with a `name` and a `reason`, which is a sentence for the reader of the report. It applies if all of its conditions hold, and a condition holds if one of its values fits:

| Condition | Values |
| --- | --- |
| `classes` | `small`, `structural`, `copy_number` |
| `tiers` | `PASS`, `check`. A mosaic call has the tier `check`. |
| `why_check` | Any reason of the tier `check`, such as `mosaic` |
| `modules` | Names of modules. Such a rule applies to findings only. |

**A rule without a condition applies to every record and to every finding.** One with `classes`, `tiers`, or `why_check` applies to records only. A rule that could never apply is refused, and so is an empty list.

```toml
[[confirm]]
name = "long"
reason = "Structural variants are not validated yet."
classes = ["structural", "copy_number"]
```

## Resources

Measured on a workstation with the commands of the Task and an invented genome of full size: 101 million records in the gVCF file, a tenth of them with a low quality, 5 million small variants, 25,000 structural ones, and 62,000 genes with 26 exons each.

| Job | Time | Memory of the program |
| --- | --- | --- |
| `cover` | 1 min 51 s | 0.02 GB |
| `integrate` | 1 min 30 s | 0.76 GB |

Each job uses one core, and more for the compression. The memory of `integrate` grows with the number of places without an answer on one chromosome. `unanswered.bed.gz` had 10 million lines and 67 MB. The lookup of a region in any of the files took less than 0.1 seconds. The
defaults, 4 GB and 4 hours, leave room for slower disks and for worse samples. Nobody has counted the places without an answer in a real sample.

## Privacy

The files hold findings, and other users get no access to them. A message of a program can hold a variant, so the messages stay in a file of the work directory. The job log gets only a reason that names no variant, no genotype, no karyotype, and no sample.

## Test a checkout

Run `./dev check gwflow-ont-integration` from the repository root. The [example](example/workflow.py) is an invented man with a deletion, a conflict, a mosaic variant, and five modules. No real sample was integrated yet. See the repository's
[contributor instructions](../../../AGENTS.md).
