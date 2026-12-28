# gwflow-ont-review-record

The schema and the rules of the signed record live here because a change to the review affects only acceptance (B6).
It leaves the benchmark results for alignment and calling intact.

Use `REVIEW_SCHEMA` to check the document, then `broken_rules(record)` for the signatures, consent and decisions.
[`review_problems(document)`](../../tools/gwflow-ont-clinical-report) does both and checks the record version first.

## Review record

Two people sign this document before a sample gets a report. The pipeline writes it, and the reviewers add the last five parts. The
[schema](src/gwflow_ont_review_record/review-record.schema.json) describes every field.

```json
{
  "schema_version": 3, "sample": "S1",
  "runs": {"R1": "…"},
  "release": {"pipeline": "0.1.0", "science_profile": 20, "reference_bundle": "GRCh38_GIABv3"},
  "results": {"align/verdict": "…", "haplotag/bam": "…", "annotation/candidates": "…"},
  "quality": [{
    "gate": "variant calling", "outcome": "flag",
    "not_passed": [{"metric": "het_hom_ratio", "value": 0.71, "outcome": "flag", "reason": null, "action": "…"}],
    "limitations": ["…"]
  }],
  "page": {"candidates": 21480, "shown": 74, "parents": ["mother", "father"], "secondary_findings": false, "must_decide": ["repeats/FXS_FMR1/1"], "facts": "…"},
  "sample_id": "LAB-2026-0001",
  "conclusion": ["The variant in KCNQ2 explains the seizures."],
  "variants": [{
    "id": "sv_INV_1", "chromosome": "chr4", "position": 400000, "end": 1300000, "mate": null, "type": "INV", "duplicated": null, "length": 900000, "reference": "N", "alternative": "<INV>",
    "decision": "report", "comment": "…", "about_question": true, "name_parents": false
  }],
  "findings": [{
    "id": "repeats/FXS_FMR1/1", "summary": "…",
    "decision": "leave_out", "comment": "The shorter copy is in the normal range.", "about_question": null, "name_parents": null
  }],
  "signatures": [
    {"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""},
    {"name": "Bo Sample", "staff_id": "BS2", "signed_on": "2026-12-21", "comment": ""}
  ]
}
```

- `runs` has a SHA-256 checksum for each sequencing run, of its `Run.identity` as JSON with sorted keys and without spaces. `results` has the checksum of every
  result of the sample. So a record counts only for the reads and the results that the reviewers saw.
- **Read `quality` before the variants.** For each gate, it has the checks of the [verdict](../gwflow-ont-samples/README.md#verdict) that did not pass or were not assessed, and what the gate cannot see. A
  changed `quality` makes the record invalid, so nobody can remove a flag.
- `page` says what the reviewers had in front of them: how many candidates there are and how many the page showed, the parents that were compared, and whether the patient agreed to findings beside the question. `facts` is the checksum of everything else that the page and the report say about the sample.
- **`page.must_decide` has the IDs of the entries that need a decision:** the finding `karyotype` if the number of chromosomes is not usual or not clear, and every candidate that ClinVar has as pathogenic or likely pathogenic. Each needs an entry with `report`, or with `leave_out` and
  the reason as its `comment`. Otherwise the record does not count. The message says how many are open, and not which, because other users can read it.
- `sample_id` is copied from the referral by a person, and must be the one in the run manifest.
- `conclusion` answers the question of the referral, also if nothing was found. It is the first thing in the report.
- **`variants` needs no genotype.** An inversion, a duplication, or a deletion has its `end`, and a junction has the other place in `mate`. `duplicated` has the first and the last base of what an insertion doubles, if it is a second copy of the bases beside it. The page and the report call it a duplication then. An allele of more than 100 bases is null. The report job compares every entry with the callset, also one that is left out.
- `findings` has what a special analysis found and no record of a VCF file can say, such as the length of a repeat, and also an unusual number of chromosomes. `summary` has to be the one of the result.
- `decision` is `report` or `leave_out`. A reported entry needs a comment, and `about_question` as true or false. **If it is false and the patient has not agreed to such findings, the record does not count.**
- `name_parents` is true or false for a reported entry if parents were compared, and null otherwise. True lets the report say what a parent has.
- **Two signers are different people** if both their staff IDs and their names differ. Case, accents, punctuation, spaces, and the order of the words in a name do not
  count. Two people with the same name have to write their names in different ways.
- **A record of an earlier version does not count.** Copy the new `unsigned.json`, and review the sample again.

**What the record proves.** It shows which results were reviewed, and that the file names two people. It does not prove who wrote it, because anyone
who can write the file can write any name. If the laboratory needs that proof, it has to come from outside the pipeline, for example from its document system.
