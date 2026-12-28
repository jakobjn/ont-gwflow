# gwflow-ont-samples

Records that the pipelines share for samples. They hold values and paths, and never open delivered files.

| Name | What it is |
| --- | --- |
| `RunManifest`, `Sample`, `Run`, `DeliveredFile`, `Records`, `Referral`, `Consent`, `Family` | The run manifest. `RunManifest.from_json(document)` raises `ManifestError` with every problem. |
| `SCHEMA` | The [JSON Schema](src/gwflow_ont_samples/run-manifest.schema.json) of the run manifest, version 1 |
| `manifest_problems(document)` | The same problems as a list, for a document that may break the schema |
| `READ_METRICS_SCHEMA` | The [JSON Schema](src/gwflow_ont_samples/read-metrics.schema.json) of the read metrics, version 1 |
| `QC_METRICS_SCHEMA`, `VERDICT_SCHEMA`, `KARYOTYPE_SCHEMA` | The JSON Schemas of the [QC metrics](#qc-metrics), the [verdict](#verdict), and the [karyotype](#karyotype), each version 1 |
| `DEPTH_CALLS_SCHEMA`, `CNV_CALLSET_SCHEMA` | The JSON Schemas of the [depth calls](#depth-calls) of one caller, and of the merged [CNV callset](#cnv-callset), each version 1 |
| `REVIEW_SCHEMA`, `review_problems(document)` | The JSON Schema of the [review record](#review-record), version 3, and one line for each reason why a record cannot be used |
| `schema_problems(document, schema)` | One line for each way in which a document breaks one of these schemas |
| `SampleReads` | The filtered uBAM file of each run of a sample. Every aligner takes this record, and a file can be without reads. |
| `PUBLIC_RUNS` | The [public reads](#public-reads) of the GIAB genomes by run ID, each a `PublicRun` |
| `AlignedSample`, `Callset` | An alignment or a compressed VCF with its index. Each file is a path or a Retained output. |

## Run manifest

The operator writes this document. `gwflow-ont-production validate` checks it against the delivered files, and
writes it again with absolute paths and the `records` of each run. The workflow reads only the second version.

```json
{
  "schema_version": 1,
  "samples": [{
    "key": "S1",
    "sample_id": "LAB-2026-0001",
    "closed": false,
    "referral": {
      "specimen_type": "blood",
      "hpo_terms": ["HP:0001250"], "gene_panel": "epilepsy 3.1",
      "consent": {"secondary_findings": false, "reanalysis": true, "data_reuse": false}
    },
    "runs": [{
      "key": "R1",
      "run_id": "e4994c62-93f9-439a-bc8f-d20c95a137a5",
      "sequencer_software": "MinKNOW 25.09.16",
      "basecall_model": "dna_r10.4.1_e8.2_400bps_sup@v5.2.0",
      "modified_base_model": "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2",
      "files": [{"path": "bam_pass/PAA12345_pass_0.bam", "format": "uBAM", "sha256": "…"}]
    }]
  }],
  "families": [{"key": "F1", "proband": "S1", "mother": "S2", "father": "S3"}]
}
```

- `key` is the Instance key. It has at most 24 letters, digits, and single underscores, and a run key has at most
  8 letters and digits. A Task that works on one run gets the key `S1.R1`. With these limits, a job name with three
  nested names of 24 characters has at most 148 of the 180 characters that gwflow allows. Job names are visible to
  every user of the cluster, so never put a name or a civil registration number in a key.
- `sample_id` is the sample ID that was entered on the sequencer. `run_id` is the `runid` of the read groups.
  MinKNOW writes both, together with the SHA-256 checksum of every BAM file, in its
  [output hash file](https://software-docs.nanoporetech.com/output-specifications/latest/protocol_formats/output_hash_file/).
- `referral` asks for neither the sex nor the affected status of a person. The measured [karyotype](#karyotype) is the only source for the sex chromosomes.
- A family has a child, the `proband`, and at least one parent. **The parents are samples of the same manifest.** A sample can be the proband of only one family. It can be a parent in any number of
  them, such as those of two sisters, but only a mother or only a father. A sample without a family needs no entry in `families`.
- `closed: true` keeps a sample in the manifest, but nothing is read or planned for it. You can set it in the manifest
  that `validate` wrote, without reading the other samples again.
- `Run.identity` is the identity of the run's Logical input: run ID, both models, and the count, bases, and digest
  of its records. It is the same for uBAM and uCRAM.

## Read metrics

[gwflow-ont-read-intake](../../tools/gwflow-ont-read-intake) retains this document for each run. The quality gate reads it.
Raise its `schema_version` with every incompatible change.

```json
{
  "schema_version": 1,
  "run_id": "e4994c62-93f9-439a-bc8f-d20c95a137a5",
  "min_read_quality": 9.0,
  "before_filter": {
    "reads": 5, "bases": 1500, "read_n50": 400, "median_read_quality": 9.0,
    "by_length": [{"from": 100, "reads": 1, "bases": 100}, …],
    "by_quality": [{"from": 5.0, "reads": 1, "bases": 100}, …]
  },
  "after_filter": {…}
}
```

- `bases` is the yield. `read_n50` is exact. `median_read_quality` is the median of the reads' mean Q-scores, rounded down to 0.1.
- Without reads, all numbers are 0 and both lists are empty.
- `by_length` counts reads and bases in steps of 100 bases, and `by_quality` in steps of 0.1. Steps without reads are left out.
- To describe a sample with several runs, add their steps. The N50 of a sample cannot be calculated from the N50 of each run. From
  the added steps, it is exact to 100 bases, and the median quality is as exact as for one run.

## QC metrics

Every Task that measures the quality of a sample retains this document, and [gwflow-ont-quality-gate](../../tools/gwflow-ont-quality-gate) reads any number
of them. A metric without a value must have a reason.

```json
{"schema_version": 1, "metrics": [
  {"metric": "mean_depth", "value": 31.42, "reason": null},
  {"metric": "contamination", "value": null, "reason": "Too few markers of the panel were covered."}
]}
```

## Verdict

[gwflow-ont-quality-gate](../../tools/gwflow-ont-quality-gate) retains one verdict for each gate and sample, whatever the outcome.

```json
{
  "schema_version": 1, "sample": "S1", "gate": "alignment", "outcome": "stop",
  "checks": [{
    "metric": "read_n50", "value": 4200, "threshold": {"stop_below": 7600}, "provisional": true,
    "outcome": "stop", "reason": null, "action": "Extract the DNA again."
  }],
  "information": [{"metric": "mean_depth", "value": 31.42, "reason": null}],
  "limitations": ["This version of the pipeline does not verify the identity of the sample. …"]
}
```

- The outcome of a check is `pass`, `flag`, `stop`, or `not_assessed`. A check that was not assessed has a reason, and makes the whole verdict a `flag` at best.
- `threshold` holds only the limits that the check has. `provisional` is true if one of the values behind the check has not been validated.
- `information` lists metrics that the gate does not judge. They do not change the outcome.
- `limitations` says what the gate never checks, whatever the sample. It does not change the outcome. Whoever shows a verdict must show it too.
- A verdict can hold a finding, such as a karyotype. Other users must not be able to read it.

## Karyotype

[gwflow-ont-karyotype](../../tools/gwflow-ont-karyotype) retains this document for every sample, also if it could not measure anything. Callers read it in
their jobs to choose the ploidy.

```json
{
  "schema_version": 1, "karyotype": "47,XY,+21", "sex_chromosomes": "XY", "reason": null, "autosome_depth": 31.2,
  "chromosomes": [{"chromosome": "chr1", "depth": 31.3, "bins": 195, "copies": 2.01, "low_copies": 1.95, "high_copies": 2.08, "whole_copies": 2}, …]
}
```

- **It counts the chromosomes in the reads.** It is neither the stated sex of a person nor a test for a gene.
- `karyotype` and `sex_chromosomes` are the text `not_confident` if the depth does not fit whole copies, or was not measured. `reason` then
  says why. Each of them can be known without the other.
- **Call chrX and chrY as haploid only if `sex_chromosomes` is exactly `XY`.** For every other value, including `not_confident`, call them as diploid.
  Then no heterozygous variant is lost.
- `copies` is the number of copies before rounding, relative to `autosome_depth`, which stands for two copies. It is the median of `bins` stretches of the chromosome, and
  `low_copies` and `high_copies` are two of their quantiles. In a mosaic, all three are shifted alike. If a part of the chromosome has another number of copies, they lie apart.
- **`whole_copies` is the number of copies if it is clear, and otherwise null.** One unclear chromosome makes the whole `karyotype` `not_confident`, but the others keep their number.

## Depth calls

Each caller of copy-number variants retains this document: [Spectre](../../tools/gwflow-ont-spectre), [QDNAseq](../../tools/gwflow-ont-qdnaseq), and [CNVpytor](../../tools/gwflow-ont-cnvpytor).

```json
{
  "schema_version": 1, "caller": "cnvpytor",
  "regions": [
    {"chromosome": "chrX", "start": 2781479, "end": 155701383, "expected_copies": 1, "reason": null},
    {"chromosome": "chrY", "start": 2781479, "end": 56887902, "expected_copies": 0, "reason": "The karyotype has no copy of this chromosome, …"}
  ],
  "calls": [{"chromosome": "chrX", "start": 31000000, "end": 31200000, "type": "DEL", "copies": 0.04}]
}
```

- Positions count from 0, and the end is not included, as in a BED file.
- `regions` is what the caller looked at. A chromosome can have many of them, because a place that the caller leaves out is a region of its own. A region without calls and without a `reason` is normal.
  With a `reason`, it was not judged, or not completely.
- `type` is `DEL` or `DUP`, relative to the expected copies. `copies` is an estimate, and null if the expected copies are not known.

## CNV callset

[gwflow-ont-cnv-merge](../../tools/gwflow-ont-cnv-merge) retains one callset for each sample.

```json
{
  "schema_version": 1, "error_mode": "read_depth",
  "not_assessed": [{"caller": "spectre", "reason": "Spectre is switched off. …"}],
  "regions": [{"caller": "qdnaseq", "chromosome": "chr1", "start": 0, "end": 750000, "expected_copies": 2, "reason": "QDNAseq leaves out the bins here. …"}, …],
  "cnvs": [{
    "id": "depth_DEL_chr1_990000_1405000", "chromosome": "chr1", "start": 990000, "end": 1405000, "type": "DEL",
    "callers": ["qdnaseq", "spectre"],
    "calls": [{"caller": "qdnaseq", "start": 990000, "end": 1200000, "copies": 0.95}, …]
  }]
}
```

- **`callers` is not a number of votes.** All of them read the depth of the same alignment, so they make the same errors. `error_mode` says this. Count the callset as one kind of evidence.
- `calls` has the positions and copies of each caller. One caller can have several calls in one variant.
- `not_assessed` lists the callers that did not run. `regions` has the regions of those that did.

## Public reads

[public-reads.json](src/gwflow_ont_samples/public-reads.json) describes the 14 alignments of HG001 to HG007 that Oxford Nanopore published in January 2025, with two flow cells for each genome:
the URL, the publisher's MD5 checksum, the run ID, the version, and the license. Production refuses these runs, and the benchmark checks its files against them. They are not in a definition of
[gwflow-ont-reference](../../pipelines/gwflow-ont-reference), because each reference release would then fetch 2 TB of reads.

[The registry of open data on AWS](https://github.com/awslabs/open-data-registry/blob/main/datasets/ont-open-data.yaml) states the license: [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/),
which excludes commercial use. **A person must decide whether the validation of a clinical pipeline is allowed under it**, before anybody downloads the reads for that.

## Review record

Two people sign this document before a sample gets a report. The pipeline writes it, and the reviewers add the last five parts. The
[schema](src/gwflow_ont_samples/review-record.schema.json) describes every field.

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
- **Read `quality` before the variants.** For each gate, it has the checks of the [verdict](#verdict) that did not pass or were not assessed, and what the gate cannot see. A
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

## Schema checks

`schema.py` checks documents against these schemas, because the frontend environment has no JSON Schema library. It supports only the keywords
that these schemas use, and stops at any other. For the run manifest, it agreed with `jsonschema` on 974 variations of a manifest.

## Files between Tasks

```python
SampleReads("S1", {"R1": intake.outputs["reads"]})
AlignedSample("S1.A3", bam=alignment.outputs["bam"], bai=alignment.outputs["bai"])
```

An aligner writes one read group for each run, with the sample key in `SM`. The key of an `AlignedSample` also names the arm.

## Test a checkout

Run `./dev check gwflow-ont-samples gwflow-ont-production` from the repository root. The records are tested through
`validate`. This package defines no Task, so it has no example. See the repository's
[contributor instructions](../../../AGENTS.md).
