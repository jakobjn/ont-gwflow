# gwflow-ont-samples

Records that the pipelines share for samples. They hold values and paths, and never open delivered files.

| Name | What it is |
| --- | --- |
| `RunManifest`, `Sample`, `Run`, `DeliveredFile`, `Records`, `Referral`, `Consent`, `Family` | The run manifest. `RunManifest.from_json(document)` raises `ManifestError` with every problem. |
| `SCHEMA` | The [JSON Schema](src/gwflow_ont_samples/run-manifest.schema.json) of the run manifest, version 1 |
| `manifest_problems(document)` | The same problems as a list, for a document that may break the schema |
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
      "specimen_type": "blood", "sex": "female", "affected": true,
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
- `closed: true` keeps a sample in the manifest, but nothing is read or planned for it. You can set it in the manifest
  that `validate` wrote, without reading the other samples again.
- `Run.identity` is the identity of the run's Logical input: run ID, both models, and the count, bases, and digest
  of its records. It is the same for uBAM and uCRAM.

`schema.py` checks the schema, because the frontend environment has no JSON Schema library. It supports only the keywords
that this schema uses, and stops at any other. It agreed with `jsonschema` on 974 variations of a manifest.

## Test a checkout

Run `./dev check gwflow-ont-samples gwflow-ont-production` from the repository root. The records are tested through
`validate`. This package defines no Task, so it has no example. See the repository's
[contributor instructions](../../../AGENTS.md).
