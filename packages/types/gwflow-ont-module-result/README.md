# gwflow-ont-module-result

The result document of a module. It needs only Python, and has no Tasks.

A module judges places in the genome that the callers of the whole genome cannot judge, such as a gene with a near copy, the mitochondrial genome, or a repeat. **Every module of a sample has
one such document, whether it ran or not.** Whoever combines or reports the results reads only these.

| Name | What it is |
| --- | --- |
| `MODULE_RESULT_SCHEMA` | The [JSON Schema](src/gwflow_ont_module_result/module-result.schema.json) of the document, version 2. Check one with `schema_problems` of [gwflow-ont-samples](../gwflow-ont-samples), and with `broken_rules`. |
| `broken_rules(document)` | One line for each contradiction that the schema cannot state |
| `Locus(name, title, genes, regions, decides=)` | One thing that a module judges |
| `ModuleResult` | Writes the document, and refuses to if a locus has no judgment |
| `RESULT_PROGRAM` | The text of `ModuleResult`, for the command of a Task |

## The document

```json
{
  "schema_version": 2, "module": "homozygosity", "sample": "S1",
  "loci": [
    {"name": "chr1", "title": "Long stretches of chr1 in which both copies are the same", "genes": [], "regions": [{"chromosome": "chr1", "start": 0, "end": 248956422}], "decides": [],
     "state": "no_finding", "not_assessed": null, "findings": []},
    {"name": "chrX", "title": "…", "genes": [], "regions": ["…"], "decides": [],
     "state": "not_assessed", "not_assessed": {"cause": "gate_failed", "reason": "The sample has one copy of chrX, so there are no two copies to compare."}, "findings": null}
  ],
  "measurements": [{"metric": "stretches_that_are_mostly_deletions", "value": 0, "reason": null}],
  "limitations": ["…"]
}
```

- **A locus is one question.** A module that can answer one question about a gene and not another has a locus for each, such as the known variants of a gene and its number of copies.
- **`loci` has every locus of the module, in every sample.** So a locus that is missing is an error, and never means that there is nothing.
- `regions` says which places the question is about, and `genes` names every gene that this concerns, also one that only shares the region.
- **`decides` says whether the module has the last word there**, and about which classes of variants: `small`, `structural`, or `copy_number`. The [integration](../../tools/gwflow-ont-integration) then gives every variant of
  the other callers in these regions the tier `check`, **also if the module gave no answer**. For the callers are known to be wrong there, and that is why the module exists. The list is empty if a module only adds
  information, and above all if its regions are whole chromosomes.
- A finding is something to tell. It is not always abnormal: the alleles of an HLA gene are a finding too. `summary` is a sentence for the reader, and `details` has the values behind it.
- `variants` of a finding holds the variants that it is about, as a VCF file has them. The integration compares them with the callset, and adds those that are missing there. Leave the list empty if the finding is no variant, or if the
  module does not know the alleles.
- `measurements` are values that a reader should know. No limit on the depth is validated yet, so the depth belongs here. Only two things about the depth can decide that a locus is not assessed: the smallest number of reads that a tool itself uses, and a place or a haplotype without any read.
- **`limitations` belongs to the findings.** Whoever shows one must show the other.

## A locus that was not assessed

| `state` | `findings` | Meaning |
| --- | --- | --- |
| `finding` | A list | There is something to tell. |
| `no_finding` | `[]` | The module looked, could have seen it, and there is none. |
| `not_assessed` | `null` | Nobody knows. `not_assessed` has the `cause`, and the `reason` as a sentence for the reader. |

| `cause` | Meaning |
| --- | --- |
| `switched_off` | The module did not run for any sample, because the science profile switches it off, or because the reference bundle lacks one of its files. |
| `gate_failed` | The module ran, and could not judge this locus in this sample. Another sample can work. |
| `always` | This pipeline judges the locus in no sample. |

A module that cannot judge a locus succeeds, and says so. A module that crashes writes no document, and nothing after it runs.

## Write a document

Put `RESULT_PROGRAM` in front of your own program in the command of the Task, and give the loci to the program as `locus.record()`. It uses only the standard library.

```python
result = ModuleResult("example", sample, loci, ["What this module can never see."])
more = ModuleResult.variant("chr1", 100, "N", "<DUP>", type="DUP", end=200)
result.assessed("GENE1", [ModuleResult.finding("copies", "The sample has 3 copies of GENE1.", [("chr1", 100, 200)], [more], copies=3)])
result.not_assessed("GENE2", "gate_failed", "No read covers GENE2.")
result.measure("read_n50", 12000)
result.write("result.json")
```

- Judge each locus exactly once. `write` raises an error if one has no judgment, so a program that skips a locus fails instead of hiding it.
- `read_copies()` gives the copies of each chromosome from the `karyotype.json` of the job. **`None` means that the number is not clear. Then the locus is `not_assessed`.** Do not take the nearest
  whole number instead: a chromosome with 2.4 copies can have a third copy in a part of the cells.
- For a module that does not run, [gwflow-ont-unassessed](../../tools/gwflow-ont-unassessed) writes the document.
- **The document holds findings.** Start the script with `umask o=`, and send the messages of the program to a file in the work directory. Other users can often read job logs.

Raise `schema_version` with every incompatible change.

## Test a checkout

Run `./dev check gwflow-ont-module-result` from the repository root. See the repository's [contributor instructions](../../../AGENTS.md).
